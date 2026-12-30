# Scales of the draws for the covariance matrices of the group-level effects
# --------------------------------------------------------------------------
#
# The Gaussian fits with shared penalties (mlvl_fixed_pls(), gamm_fixed_pls())
# or with a shared relative covariance factor (slopes_fixed_theta()) use one
# ratio of the group-level SDs to the residual SD for all projected draws. If
# the submodel nearly reproduces some draws, the residual SD differs much
# between the draws, and the shared ratio does not fit the draws. The projected
# coefficients depend little on this ratio, but the covariance matrix of a
# group-level term in draw s,
#   Sigma_ks = mean_j(b_kjs b_kjs') + sigma_s^2 mean_j(C_kj),
# contains the conditional covariance sigma_s^2 C_kj, which depends on it. So
# this part uses the relative covariance factor of draw s, exp(l_s) times the
# shared one, for C_kj and for sigma_s. l_s minimizes the REML criterion of draw
# s over a grid. One factorization per grid point serves all draws. The
# projected coefficients and their residual SD stay those at the shared factor.

# The step of the grid of l_s and the largest number of steps from l = 0 (the
# shared factor), for draws whose ratio of the group-level SDs to the residual
# SD differs from the shared one by a factor of up to about exp(6):
draw_scales_step <- 0.5
draw_scales_max <- 14L

# The scales l_s of the `n_s` draws. `eval_l(l)` gives, for the shared factor
# times exp(l), a list with the penalized residual sums of squares `pwrss` of
# the draws and the log determinants `logdet` of the REML criterion
#   logdet + df log(pwrss)
# (up to a constant). `add` is added to `pwrss`: the increase of `pwrss` by a
# binding constraint (monotonic projection of mo() terms) at the shared factor,
# which stands for the increase at the other factors. Values that are not
# finite, and an error, exclude the grid point. The grid starts at two steps on
# both sides of 0 and grows until each draw has two grid points on both sides of
# its minimum, at most to `draw_scales_max` steps from 0 and not beyond a grid
# point that is excluded for all these draws. l_s is the minimum of a spline
# through the criteria at the grid points. A draw without finite values, or with
# a criterion that does not depend on l (for example with a factor of 0), keeps
# the shared factor and does not make the grid grow. Returns a list with the
# vectors `l` (l_s) and `sig2_ratio`, the residual variance of the draw at
# exp(l_s) divided by that at the shared factor.
draw_scales <- function(eval_l, df, n_s, add = 0) {
  add <- rep_len(add, n_s)
  if (n_s == 1L && add == 0) {
    # The shared factor is that of the draw.
    return(list(l = 0, sig2_ratio = 1))
  }
  # The logs of `pwrss` and the criteria at the grid points (draws in the rows):
  lp <- matrix(numeric(), n_s, 0)
  vals <- lp
  add_col <- function(i, left = FALSE) {
    v <- tryCatch({
      e <- eval_l(i * draw_scales_step)
      lp_i <- log(e$pwrss + add)
      list(lp = lp_i, crit = e$logdet + df * lp_i)
    }, error = function(e) NULL) %||%
      list(lp = rep(NA, n_s), crit = rep(NA, n_s))
    v$crit[!is.finite(v$crit)] <- Inf
    lp <<- if (left) cbind(v$lp, lp) else cbind(lp, v$lp)
    vals <<- if (left) cbind(v$crit, vals) else cbind(vals, v$crit)
  }
  idx <- -2:2
  for (i in idx) add_col(i)
  # Whether the criterion `v` of a draw does not determine l_s:
  is_flat <- function(v) {
    v <- v[is.finite(v)]
    length(v) == 0 || max(v) - min(v) <= 1e-8 * max(1, abs(min(v)))
  }
  repeat {
    vals_l <- vals[!apply(vals, 1, is_flat), , drop = FALSE]
    i_min <- apply(vals_l, 1, which.min)
    n_i <- length(idx)
    lower <- any(i_min <= 2L) && idx[1] > -draw_scales_max &&
      any(is.finite(vals_l[, 1]))
    upper <- any(i_min >= n_i - 1L) && idx[n_i] < draw_scales_max &&
      any(is.finite(vals_l[, n_i]))
    if (!lower && !upper) {
      break
    }
    if (lower) {
      idx <- c(idx[1] - 1L, idx)
      add_col(idx[1], left = TRUE)
    }
    if (upper) {
      idx <- c(idx, idx[length(idx)] + 1L)
      add_col(idx[length(idx)])
    }
  }
  grid <- idx * draw_scales_step
  l_s <- vapply(seq_len(n_s), function(s) {
    v <- vals[s, ]
    ok <- is.finite(v)
    if (is_flat(v)) {
      return(0)
    }
    i <- which.min(v)
    if (i == 1L || i == length(v) || !all(ok[i + c(-1, 1)])) {
      return(grid[i])
    }
    stats::optimize(stats::splinefun(grid[ok], v[ok], method = "fmm"),
                    grid[i + c(-1, 1)], tol = 1e-3)$minimum
  }, numeric(1))
  sig2_ratio <- vapply(seq_len(n_s), function(s) {
    ok <- is.finite(vals[s, ])
    if (l_s[s] == 0 || sum(ok) < 2L) {
      return(1)
    }
    lp_fun <- stats::splinefun(grid[ok], lp[s, ok], method = "fmm")
    exp(lp_fun(l_s[s]) - lp_fun(0))
  }, numeric(1))
  return(list(l = l_s, sig2_ratio = sig2_ratio))
}

# The matrices mean_j(C_kj) (see above) for the output `scales` of
# draw_scales(), multiplied by `scales$sig2_ratio`: times the residual variance
# at the shared factor, they give the conditional covariance matrices.
# `cov_fun(l)` gives them for the shared factor times exp(l), as a list with one
# element per term: a covariance matrix, a vector of variances, or `NULL`. They
# are interpolated between three points of the grid of l (see
# draw_scales_interp()). If `cov_fun` stops at a grid point, the three points
# move towards 0, and a scale beyond them uses the last of them. Returns a list
# with one element per draw, each a list as from `cov_fun`.
draw_scales_cov <- function(cov_fun, scales) {
  covs <- list()
  # `NULL` at a grid point with an error and outside of the grid:
  cov_i <- function(i) {
    if (abs(i) > draw_scales_max) {
      return(NULL)
    }
    key <- as.character(i)
    if (is.null(covs[[key]])) {
      covs[[key]] <<- list(if (i == 0) {
        cov_fun(0)
      } else {
        tryCatch(cov_fun(i * draw_scales_step), error = function(e) NULL)
      })
    }
    covs[[key]][[1]]
  }
  Map(function(l, ratio) {
    pos <- l / draw_scales_step
    i <- round(pos)
    out <- if (abs(pos - i) < 1e-9) cov_i(i) else NULL
    if (is.null(out)) {
      covs_3 <- lapply(i + (-1:1), cov_i)
      while (i != 0 && any(vapply(covs_3, is.null, logical(1)))) {
        i <- i - sign(i)
        covs_3 <- lapply(i + (-1:1), cov_i)
      }
      out <- if (any(vapply(covs_3, is.null, logical(1)))) {
        cov_i(0)
      } else {
        d <- min(max(pos - i, -1), 1)
        lapply(seq_along(covs_3[[1]]), function(k) {
          draw_scales_interp(lapply(covs_3, `[[`, k), d = d)
        })
      }
    }
    lapply(out, function(m) if (is.null(m)) NULL else ratio * m)
  }, scales$l, scales$sig2_ratio)
}

# Interpolates between the covariance matrices (or vectors of variances) `ms` of
# three grid points at the position `d` (from -1 to 1, 0 is the middle point)
# with a parabola: on the scale of the log variances and of the correlations.
# The variances grow with exp(2 l) for a small factor and reach a constant if
# the data dominate, so their logs are close to linear in l in both cases. If
# the parabola does not give a correlation matrix, the correlations are
# interpolated linearly.
draw_scales_interp <- function(ms, d) {
  if (is.null(ms[[1]])) {
    return(NULL)
  }
  wts <- c(d * (d - 1) / 2, 1 - d^2, d * (d + 1) / 2)
  mix <- function(vs) {
    vs <- do.call(cbind, vs)
    pos <- rowSums(!(vs > 0)) == 0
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
    m <- m / tcrossprod(s)
    diag(m) <- 1
    m
  })
  mix_cors <- function(wts) Reduce(`+`, Map(`*`, cors, wts))
  out <- mix_cors(wts)
  if (min(eigen(out, symmetric = TRUE, only.values = TRUE)$values) < 0) {
    out <- mix_cors(c(max(-d, 0), 1 - abs(d), max(d, 0)))
  }
  out * tcrossprod(sds)
}
