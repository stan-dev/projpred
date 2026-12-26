# Response-scale functions of the latent projection for more than one
# predicted distributional parameter (dpar; see `R/dpars.R`). The latent
# predictions `lpreds` are a named list with one S x N matrix per dpar.
# `family$latent_ilink` gets this list and gives the S x N expected values;
# `family$latent_ll_oscale` gets the list itself (as `ilpreds`). The lost
# signal of each dpar has its own SD (`lost_sd` is a named list with one
# vector of length S per dpar), and the lost signals are independent Gaussian
# noise terms on the latent scales (see extend_family()). The independence is
# an approximation: the lost signals of the dpars come from the same draws and
# can be correlated.

# Is there a lost signal in one of the dpars?
has_lost_signal_dpars <- function(lost_sd) {
  if (!is.list(lost_sd)) {
    return(has_lost_signal(lost_sd))
  }
  return(any(vapply(lost_sd, has_lost_signal, logical(1))))
}

# The latent predictions `lpreds` (a named list of S x N matrices) shifted by
# the lost signals `lost_sd` (a named list of S x N matrices) times `e` (a list
# of matrices or numbers, one per dpar):
shift_lpreds <- function(lpreds, lost_sd, e) {
  if (!is.null(names(lost_sd))) {
    lost_sd <- lost_sd[names(lpreds)]
  }
  out <- lpreds
  for (k in seq_along(lpreds)) {
    out[[k]] <- lpreds[[k]] + lost_sd[[k]] * e[[k]]
  }
  return(out)
}

# Like ll_at_stacked(), but `lp_fun(j)` gives a named list of matrices (one per
# dpar), and the matrices of each dpar are stacked along the columns.
ll_at_stacked_dpars <- function(ll_at, lp_fun, n, cols, each, first = FALSE,
                                max_el = 2e6) {
  m <- length(cols)
  j <- 1L
  while (j <= n) {
    lp1 <- lp_fun(j)
    nrows <- nrow(lp1[[1]])
    per <- max(1L, floor(max_el / (nrows * max(m, 1L))))
    idx <- j:min(n, j + per - 1L)
    lps <- c(list(lp1), lapply(idx[-1], lp_fun))
    lp <- lapply(setNames(nm = names(lp1)), function(dpar) {
      do.call(cbind, lapply(lps, "[[", dpar))
    })
    res <- ll_at(lp, rep(cols, times = length(idx)), first = first)
    if (!is.matrix(res)) {
      return(res)
    }
    il <- attr(res, "ilpreds")
    for (k in seq_along(idx)) {
      bc <- (k - 1L) * m + seq_len(m)
      res_k <- res[, bc, drop = FALSE]
      if (!is.null(il)) {
        attr(res_k, "ilpreds") <- il[, bc, drop = FALSE]
      }
      each(idx[k], res_k)
    }
    j <- max(idx) + 1L
  }
  return(NULL)
}

# Log of the integral of exp(ll(lpreds + lost_sd * e)) over e ~ N(0, I_2), for
# each element of the matrices in `lpreds` (a named list of two S x N
# matrices; `lost_sd` is a list of two vectors of length S). This is
# lost_ll_integrate() for two dpars: a first pass with the product of the
# Gauss-Hermite `nodes` gives the discrete posterior moments of e. An element
# keeps this result unless the posterior is narrow (a variance below 0.7) or
# far from 0 (a mean component above 1 in absolute value). For the other
# elements, safeguarded Newton steps (gradient and Hessian from finite
# differences) go to the mode of ll(lpreds + lost_sd * e) - |e|^2 / 2, and the
# final pass puts the product nodes at the mode, transformed by the Cholesky
# factor of the inverse of the negative Hessian (the identity if it is not
# positive definite). `ll_at(lp, cols, first)` as in lost_ll_integrate(), with
# `lp` a named list of matrices. `on_first(g, il)` gets attribute "ilpreds" of
# the output of `ll_at()` at product node g (weight `w[g]` of the output of
# gh_product()).
lost_ll_integrate_dpars <- function(ll_at, lpreds, lost_sd, nodes,
                                    maxit = 25L, delta = 1e-3,
                                    on_first = NULL, max_el = 2e6) {
  if (length(lpreds) != 2L) {
    stop("The integration over the lost signal supports at most two ",
         "predicted distributional parameters. Use `latent_lost = \"none\"`.")
  }
  S <- nrow(lpreds[[1]])
  N <- ncol(lpreds[[1]])
  sdm <- lapply(lost_sd, function(sd_k) matrix(sd_k, nrow = S, ncol = N))
  grid <- gh_product(nodes)
  x1 <- grid$x1
  x2 <- grid$x2
  lw <- log(grid$w)
  # First pass: the log of the Gauss-Hermite sum and the sums for the discrete
  # posterior moments of e (scaled by exp(-mx)):
  mx <- na_el <- inf_el <- NULL
  s0 <- s1 <- s2 <- s11 <- s22 <- s12 <- NULL
  first_node <- function(g, lt) {
    if (!is.null(on_first)) {
      on_first(g, attr(lt, "ilpreds"))
    }
    lt <- unclass(lt) + lw[g]
    attr(lt, "ilpreds") <- NULL
    if (is.null(mx)) {
      na_el <<- inf_el <<- FALSE
      mx <<- lt
      mx[is.na(mx) | mx == Inf] <<- -Inf
      s0 <<- s1 <<- s2 <<- s11 <<- s22 <<- s12 <<- array(0, dim(mx))
    }
    if (anyNA(lt) || isTRUE(max(lt) == Inf)) {
      na_el <<- na_el | is.na(lt)
      inf_el <<- inf_el | (!is.na(lt) & lt == Inf)
      lt[is.na(lt) | lt == Inf] <- -Inf
    }
    mx_new <- pmax(mx, lt)
    shift <- mx_new
    shift[!is.finite(shift)] <- 0
    a <- exp(mx - shift)
    b <- exp(lt - shift)
    s0 <<- s0 * a + b
    s1 <<- s1 * a + b * x1[g]
    s2 <<- s2 * a + b * x2[g]
    s11 <<- s11 * a + b * x1[g]^2
    s22 <<- s22 * a + b * x2[g]^2
    s12 <<- s12 * a + b * x1[g] * x2[g]
    mx <<- mx_new
    invisible(NULL)
  }
  res <- ll_at_stacked_dpars(
    ll_at, function(g) shift_lpreds(lpreds, sdm, list(x1[g], x2[g])),
    length(lw), cols = seq_len(N), each = first_node, first = TRUE,
    max_el = max_el
  )
  if (!is.null(res)) {
    return(res)
  }
  out <- mx + log(s0)
  out[inf_el] <- Inf
  out[na_el] <- NA_real_
  m1 <- s1 / s0
  m2 <- s2 / s0
  v1 <- s11 / s0 - m1^2
  v2 <- s22 / s0 - m2^2
  need <- is.finite(out) & (sdm[[1]] > 0 | sdm[[2]] > 0) &
    (v1 < 0.7 | v2 < 0.7 | abs(m1) > 1 | abs(m2) > 1)
  need[is.na(need)] <- FALSE
  cols <- which(colSums(need) > 0)
  if (length(cols) == 0) {
    return(out)
  }
  lp <- lapply(lpreds, function(lp_k) lp_k[, cols, drop = FALSE])
  sdc <- lapply(sdm, function(sd_k) sd_k[, cols, drop = FALSE])
  e1 <- m1[, cols, drop = FALSE]
  e2 <- m2[, cols, drop = FALSE]
  e1[!is.finite(e1)] <- 0
  e2[!is.finite(e2)] <- 0
  # h() at several points `es` (a list of lists of two matrices) in one
  # stacked call:
  h_list <- function(es) {
    out_h <- vector("list", length(es))
    res_h <- ll_at_stacked_dpars(
      ll_at, function(k) shift_lpreds(lp, sdc, es[[k]]), length(es),
      cols = cols, each = function(k, r) {
        out_h[[k]] <<- unclass(r) - (es[[k]][[1]]^2 + es[[k]][[2]]^2) / 2
      }, max_el = max_el
    )
    if (!is.null(res_h)) {
      stop("Unexpected structure for the output of `latent_ll_oscale`.")
    }
    out_h
  }
  h0 <- h_list(list(list(e1, e2)))[[1]]
  # The gradient, the Hessian and the inverse of the negative Hessian:
  derivs <- function(e1, e2, h0) {
    hs <- h_list(list(
      list(e1 + delta, e2), list(e1 - delta, e2),
      list(e1, e2 + delta), list(e1, e2 - delta),
      list(e1 + delta, e2 + delta), list(e1 - delta, e2 - delta)
    ))
    g1 <- (hs[[1]] - hs[[2]]) / (2 * delta)
    g2 <- (hs[[3]] - hs[[4]]) / (2 * delta)
    h11 <- (hs[[1]] - 2 * h0 + hs[[2]]) / delta^2
    h22 <- (hs[[3]] - 2 * h0 + hs[[4]]) / delta^2
    h12 <- (hs[[5]] - hs[[1]] - hs[[3]] + 2 * h0 - hs[[2]] - hs[[4]] +
              hs[[6]]) / (2 * delta^2)
    dt <- h11 * h22 - h12^2
    ok <- is.finite(g1) & is.finite(g2) & is.finite(h11) & is.finite(h22) &
      is.finite(h12)
    nd <- ok & h11 < 0 & dt > 0
    list(g1 = g1, g2 = g2, h11 = h11, h22 = h22, h12 = h12, dt = dt, ok = ok,
         nd = nd)
  }
  converged <- FALSE
  for (it in seq_len(maxit)) {
    dv <- derivs(e1, e2, h0)
    st1 <- ifelse(dv$nd, -(dv$h22 * dv$g1 - dv$h12 * dv$g2) / dv$dt,
                  sign(dv$g1))
    st2 <- ifelse(dv$nd, -(dv$h11 * dv$g2 - dv$h12 * dv$g1) / dv$dt,
                  sign(dv$g2))
    st1[!dv$ok] <- 0
    st2[!dv$ok] <- 0
    st1 <- pmax(pmin(st1, 3), -3)
    st2 <- pmax(pmin(st2, 3), -3)
    sc1 <- ifelse(dv$nd, pmin(1, sqrt(pmax(-dv$h22 / dv$dt, 0))), 1)
    sc2 <- ifelse(dv$nd, pmin(1, sqrt(pmax(-dv$h11 / dv$dt, 0))), 1)
    if (all(abs(st1) < 0.01 * sc1 & abs(st2) < 0.01 * sc2)) {
      converged <- TRUE
      break
    }
    n1 <- e1 + st1
    n2 <- e2 + st2
    h_new <- h_list(list(list(n1, n2)))[[1]]
    # Halve the steps that decrease the objective:
    for (halving in seq_len(10)) {
      worse <- !(h_new >= h0 - 1e-12)
      worse[is.na(worse)] <- TRUE
      worse[!is.finite(h0)] <- FALSE
      if (!any(worse)) {
        break
      }
      st1[worse] <- st1[worse] / 2
      st2[worse] <- st2[worse] / 2
      n1[worse] <- e1[worse] + st1[worse]
      n2[worse] <- e2[worse] + st2[worse]
      h_new <- h_list(list(list(n1, n2)))[[1]]
    }
    e1 <- n1
    e2 <- n2
    h0 <- h_new
  }
  if (!converged) {
    dv <- derivs(e1, e2, h0)
  }
  # The Cholesky factor of the inverse of the negative Hessian (the identity
  # where the Hessian is not negative definite), with its eigenvalues capped
  # at 1 (the prior variance), as the scale of the 1-D integration is capped:
  cc <- cap_eigen2(ifelse(dv$nd, -dv$h22 / dv$dt, 1),
                   ifelse(dv$nd, dv$h12 / dv$dt, 0),
                   ifelse(dv$nd, -dv$h11 / dv$dt, 1))
  c11 <- cc$a
  c12 <- cc$b
  c22 <- cc$c
  l11 <- sqrt(c11)
  l21 <- c12 / l11
  l22 <- sqrt(pmax(c22 - l21^2, 0))
  bad <- !(is.finite(l11) & is.finite(l22) & l11 > 0 & l22 > 0)
  l11[bad] <- 1
  l21[bad] <- 0
  l22[bad] <- 1
  ad <- NULL
  res_ad <- ll_at_stacked_dpars(
    ll_at, function(g) {
      shift_lpreds(lp, sdc, list(e1 + l11 * x1[g],
                                 e2 + l21 * x1[g] + l22 * x2[g]))
    }, length(lw), cols = cols,
    each = function(g, r) {
      z1 <- e1 + l11 * x1[g]
      z2 <- e2 + l21 * x1[g] + l22 * x2[g]
      lt <- unclass(r) + lw[g] - (z1^2 + z2^2) / 2 + (x1[g]^2 + x2[g]^2) / 2
      ad <<- if (is.null(ad)) lt else log_add_exp(ad, lt)
    }, max_el = max_el
  )
  if (!is.null(res_ad)) {
    stop("Unexpected structure for the output of `latent_ll_oscale`.")
  }
  ad <- ad + log(l11) + log(l22)
  sub <- out[, cols, drop = FALSE]
  use_ad <- need[, cols, drop = FALSE] & is.finite(ad)
  sub[use_ad] <- ad[use_ad]
  out[, cols] <- sub
  return(out)
}

# The symmetric 2 x 2 matrices with the elements `a` (1, 1), `b` (1, 2) and
# `c` (2, 2) (vectors) with their eigenvalues capped at `cap`. Returns a list
# with the new elements `a`, `b` and `c`.
cap_eigen2 <- function(a, b, c, cap = 1) {
  m <- (a + c) / 2
  r <- sqrt(((a - c) / 2)^2 + b^2)
  ev1 <- m + r
  ev2 <- m - r
  capped <- is.finite(ev1) & ev1 > cap
  if (!any(capped)) {
    return(list(a = a, b = b, c = c))
  }
  # (The eigenvector of `ev1` is (cos(th), sin(th)).)
  th <- atan2(2 * b, a - c) / 2
  cs <- cos(th)
  sn <- sin(th)
  ev1 <- pmin(ev1, cap)
  ev2 <- pmin(ev2, cap)
  a[capped] <- (ev1 * cs^2 + ev2 * sn^2)[capped]
  b[capped] <- ((ev1 - ev2) * cs * sn)[capped]
  c[capped] <- (ev1 * sn^2 + ev2 * cs^2)[capped]
  return(list(a = a, b = b, c = c))
}

# The product of the Gauss-Hermite rule `nodes` (see gh_normal()) with itself:
# the node coordinates `x1` and `x2` and the weights `w`.
gh_product <- function(nodes) {
  n <- length(nodes$x)
  i1 <- rep(seq_len(n), times = n)
  i2 <- rep(seq_len(n), each = n)
  return(list(x1 = nodes$x[i1], x2 = nodes$x[i2],
              w = nodes$w[i1] * nodes$w[i2]))
}

# latent_oscale_lost() for more than one predicted dpar: `lpreds` and
# `lost_sd` are named lists (see above), and `ilpreds` is the output of
# `family$latent_ilink` for `lpreds` (the expected values). Returns a list with
# elements `ll` and `epred` (`NULL` for `epred = FALSE`).
latent_oscale_lost_dpars <- function(family, lpreds, ilpreds, lost_sd, dis,
                                     y_oscale, wobs, cens, cl_ref,
                                     wdraws_ref = rep(1, length(cl_ref)),
                                     epred = TRUE, data_oscale = NULL) {
  if (!has_lost_signal_dpars(lost_sd)) {
    ll <- call_oscale(
      family$latent_ll_oscale,
      lpreds, dis = dis, y_oscale = y_oscale, wobs = wobs, cens = cens,
      cl_ref = cl_ref, wdraws_ref = wdraws_ref, data_oscale = data_oscale
    )
    return(list(ll = ll, epred = if (epred) ilpreds))
  }
  nodes <- latent_lost_nodes(2L)
  ll_at <- function(lp, cols, first = FALSE) {
    data_cols <- oscale_rows(data_oscale, cols)
    out <- call_oscale(
      family$latent_ll_oscale,
      lp, dis = dis, y_oscale = y_oscale[cols], wobs = wobs[cols],
      cens = if (is.null(dim(cens))) cens[cols] else cens[cols, , drop = FALSE],
      cl_ref = cl_ref, wdraws_ref = wdraws_ref, data_oscale = data_cols
    )
    if (epred && first) {
      attr(out, "ilpreds") <- call_oscale(family$latent_ilink, lp,
                                          cl_ref = cl_ref,
                                          wdraws_ref = wdraws_ref,
                                          data_oscale = data_cols)
    }
    out
  }
  w_grid <- gh_product(nodes)$w
  ep <- NULL
  on_first <- function(g, il) {
    if (!epred) {
      return(invisible(NULL))
    }
    ep_g <- w_grid[g] * il
    ep <<- if (is.null(ep)) ep_g else ep + ep_g
    invisible(NULL)
  }
  ll <- lost_ll_integrate_dpars(ll_at, lpreds = lpreds, lost_sd = lost_sd,
                                nodes = nodes, on_first = on_first)
  if (!is.matrix(ll)) {
    stop("Unexpected structure for the output of `latent_ll_oscale`.")
  }
  attr(ll, "ilpreds") <- NULL
  if (!is.null(ep)) {
    dimnames(ep) <- dimnames(ilpreds)
  }
  return(list(ll = ll, epred = ep))
}

# The latent predictions `lpreds` (a named list of S x N matrices) of the
# resampled projected draws `draw_inds`, for proj_predict() with more than one
# predicted dpar. With a lost signal, each element (draw and observation) is
# shifted to a node of the product of the Gauss-Hermite rules, drawn with the
# probability of its weight, so that `family$latent_ppd_oscale()` draws from
# the predictive distribution that latent_oscale_lost_dpars() integrates.
latent_lpreds_resamp_lost <- function(lpreds, lost_sd, draw_inds) {
  out <- lapply(lpreds, function(lp) lp[draw_inds, , drop = FALSE])
  if (!has_lost_signal_dpars(lost_sd)) {
    return(out)
  }
  if (length(lpreds) != 2L) {
    stop("The integration over the lost signal supports at most two ",
         "predicted distributional parameters. Use `latent_lost = \"none\"`.")
  }
  grid <- gh_product(latent_lost_nodes(2L))
  nobs <- ncol(lpreds[[1]])
  node <- sample.int(length(grid$w), size = length(draw_inds) * nobs,
                     replace = TRUE, prob = grid$w)
  x <- list(grid$x1[node], grid$x2[node])
  for (k in seq_along(out)) {
    sd_k <- matrix(lost_sd[[names(out)[k]]][draw_inds], nrow = nrow(out[[k]]),
                   ncol = nobs)
    out[[k]] <- out[[k]] + sd_k * x[[k]]
  }
  return(out)
}

# latent_epred_lost() for more than one predicted dpar: the mean of the
# outputs of `family$latent_ilink` over the product of the Gauss-Hermite
# nodes of the lost signals.
latent_epred_lost_dpars <- function(family, lpreds, ilpreds, lost_sd, cl_ref,
                                    wdraws_ref = rep(1, length(cl_ref)),
                                    data_oscale = NULL) {
  if (!has_lost_signal_dpars(lost_sd)) {
    return(ilpreds)
  }
  if (length(lpreds) != 2L) {
    stop("The integration over the lost signal supports at most two ",
         "predicted distributional parameters. Use `latent_lost = \"none\"`.")
  }
  grid <- gh_product(latent_lost_nodes(2L))
  out <- NULL
  for (g in seq_along(grid$w)) {
    il_g <- call_oscale(
      family$latent_ilink,
      shift_lpreds(lpreds, lost_sd, list(grid$x1[g], grid$x2[g])),
      cl_ref = cl_ref, wdraws_ref = wdraws_ref, data_oscale = data_oscale
    )
    out <- if (is.null(out)) grid$w[g] * il_g else out + grid$w[g] * il_g
  }
  dimnames(out) <- dimnames(ilpreds)
  return(out)
}
