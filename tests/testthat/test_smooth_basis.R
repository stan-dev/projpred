# Projected draws of smooth terms in the basis of the reference model fit (see
# `R/smooth_basis.R`). The reference models are custom reference models without
# Stan: an empty `brmsfit` (brms::brm(empty = TRUE)) and an object of class
# `stanreg` with the elements `jam` and `x` that rstanarm::stan_gamm4() makes
# (from mgcv::jagam(diagonalize = TRUE), as in stan_gamm4()).

n_sb <- 150L
idx_sb <- seq_len(n_sb)
dat_sb <- data.frame(x = (sin(1.7 * idx_sb) + 1) / 2,
                     z = (cos(2.3 * idx_sb) + 1) / 2,
                     w = (sin(0.9 * idx_sb + 1) + 1) / 2,
                     v = cos(0.4 * idx_sb),
                     wt = 1 + 0.5 * sin(3.1 * idx_sb),
                     tr = 5 + idx_sb %% 4)
eta_sb <- sin(2 * pi * dat_sb$x) + dat_sb$z * dat_sb$w + 0.5 * dat_sb$v
dat_sb$y <- eta_sb + 0.3 * sin(5.1 * idx_sb)
dat_sb$yb <- round(dat_sb$tr * plogis(eta_sb))
dat_sb$g <- factor(paste0("g", idx_sb %% 6))
# A factor for the smooth terms with a `by` variable:
dat_sb$id <- factor(c("a", "b", "c")[idx_sb %% 3 + 1])
ndr_sb <- 25L
eta_draws_sb <- sapply(seq_len(ndr_sb), function(s) {
  eta_sb + 0.05 * sin(s * idx_sb + s)
})
# With group effects (for the GAMM submodels):
eff_g_sb <- c(-0.6, -0.3, 0, 0.2, 0.4, 0.5)
eta_draws_g_sb <- eta_draws_sb + eff_g_sb[as.integer(dat_sb$g)]

# The warnings of init_refmodel() for these custom reference models:
muffle_refmodel_warnings <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("cvrefbuilder", conditionMessage(w))) {
      invokeRestart("muffleWarning")
    }
  })
}

# A projection with the custom reference model of `fit`. `wcol`: the column of
# the observation weights (or `NULL`). `data`: the reference model data.
# `fixed_basis`: the value of option `projpred.smooth_fixed_basis` (`FALSE`:
# the fits of mgcv::gam()).
prj_sb <- function(fit, fml, predictor_terms, family = gaussian(),
                   eta_draws = eta_draws_sb, wcol = NULL, data = dat_sb,
                   fixed_basis = FALSE, ...) {
  withr::local_options(projpred.smooth_fixed_basis = fixed_basis)
  resp <- as.character(fml[[2]])
  refm <- muffle_refmodel_warnings(init_refmodel(
    fit, data = data, formula = fml, family = family,
    ref_predfun = function(fit, newdata = NULL) {
      if (!is.null(newdata)) stop("Unexpected `newdata`.")
      eta_draws
    },
    extract_model_data = function(object, newdata, wrhs = NULL, orhs = NULL,
                                  extract_y = TRUE) {
      list(y = newdata[[resp]],
           weights = if (is.null(wcol)) rep(1, nrow(newdata)) else
             newdata[[wcol]],
           offset = rep(0, nrow(newdata)))
    },
    dis = if (family$family == "gaussian") rep(0.3, ncol(eta_draws))
  ))
  project(refm, predictor_terms = predictor_terms, verbose = FALSE, ...)
}

brmsfit_sb <- function(fml) {
  suppressMessages(brms::brm(fml, data = dat_sb, empty = TRUE))
}

stanreg_sb <- function(fml) {
  dat_j <- dat_sb
  dat_j$temp_y <- 1
  jd <- mgcv::jagam(update(fml, temp_y ~ .), family = gaussian(),
                    data = dat_j, file = tempfile(fileext = ".jags"),
                    diagonalize = TRUE)
  X <- jd$jags.data$X
  colnames(X) <- jd$pregam$term.names
  structure(list(jam = jd$pregam, x = X), class = "stanreg")
}

# The brms basis (`Xs`, `Zs_*`) with the brms parameter names as column names.
brms_basis_sb <- function(fit) {
  sdat <- brms::standata(fit)
  X <- sdat$Xs
  colnames(X) <- paste0("bs_", colnames(X))
  for (nm in grep("^Zs_", names(sdat), value = TRUE)) {
    jk <- as.integer(strsplit(sub("^Zs_", "", nm), "_")[[1]])
    lab <- sub("_1$", "",
               colnames(sdat$Xs)[attr(sdat$Xs, "smcols")[[jk[1]]][1]])
    Z <- sdat[[nm]]
    colnames(Z) <- paste0("s_", lab, "_", jk[2], "[", seq_len(ncol(Z)), "]")
    X <- cbind(X, Z)
  }
  return(X)
}

# The SD blocks of a brms basis from brms_basis_sb(): for each SD column, the
# coefficient columns.
brms_blocks_sb <- function(X_sm) {
  s_nms <- grep("^s_", colnames(X_sm), value = TRUE)
  sd_of <- sub("^s_", "sds_", sub("\\[[0-9]+\\]$", "", s_nms))
  split(s_nms, sd_of)
}

# The SD blocks of an object from stanreg_sb(), as in rstanarm::stan_gamm4():
# by the ranks of the penalties. For each SD parameter, the coefficient
# columns.
stanreg_blocks_sb <- function(fit) {
  blocks <- list()
  sp_nms <- names(fit$jam$sp)
  sp_i <- 0L
  for (sm in fit$jam$smooth) {
    col_i <- sm$first.para - 1L
    for (r in sm$rank) {
      sp_i <- sp_i + 1L
      blocks[[paste0("smooth_sd[", sp_nms[sp_i], "]")]] <-
        colnames(fit$x)[col_i + seq_len(r)]
      col_i <- col_i + r
    }
  }
  return(blocks)
}

# Checks that the columns of the smooth terms in `m` (from as.matrix()) and the
# basis `X_sm` (columns named as the parameters) give the linear predictor of
# the projection, with `X_par` (the intercept and parametric columns):
expect_lp_rebuilt <- function(m, prj, X_par, X_sm, info, ...) {
  X <- cbind(X_par, X_sm[, intersect(colnames(X_sm), colnames(m)),
                         drop = FALSE])
  lp <- m[, colnames(X), drop = FALSE] %*% t(X)
  lp_prj <- proj_linpred(prj, transform = FALSE, integrated = FALSE,
                         ...)$pred
  # (A clustered projection gives the weights of the draws as an attribute.)
  expect_equal(matrix(lp, nrow(lp)), matrix(lp_prj, nrow(lp_prj)),
               tolerance = 1e-8, info = info)
}

# Checks the SD columns: with the penalty sig2 / SD^2 on the coefficients of
# each SD block (as in the mixed-model form of the smooth terms), the penalized
# weighted least-squares fit to the working response of each submodel fit (at
# the working weights of the fit) gives the projected coefficients. `blocks`:
# for each SD column, the coefficient columns.
expect_sds_reproduce_fit <- function(m, prj, X_par, X_sm, blocks, info) {
  X <- cbind(X_par, X_sm)
  for (s in seq_along(prj$outdmin)) {
    fit_s <- prj$outdmin[[s]]
    pen <- setNames(rep(0, ncol(X)), colnames(X))
    for (sd_nm in names(blocks)) {
      pen[blocks[[sd_nm]]] <- fit_s$sig2 / m[s, sd_nm]^2
    }
    eta_s <- fit_s$linear.predictors
    z_s <- eta_s + (fit_s$y - fit_s$fitted.values) /
      fit_s$family$mu.eta(eta_s)
    wX <- X * fit_s$weights
    theta <- solve(crossprod(wX, X) + diag(pen), crossprod(wX, z_s))
    expect_equal(drop(theta), m[s, colnames(X)], tolerance = 1e-6,
                 info = paste(info, "draw", s))
  }
}

# `prj` with the smoothing parameters `sp_idxs` of the first submodel fit (for
# a gamm4 fit: of its `gam` part) set to `value`. If `sp_zero` is given, the
# fit gets it as attribute `projpred_sp_zero` (as.matrix.projection() sets
# this attribute itself only for gamm4 fits).
prj_set_sp <- function(prj, sp_idxs, value = 1e10, sp_zero = NULL) {
  set_sp <- function(fit) {
    fit$sp[sp_idxs] <- value
    if (!is.null(fit$full.sp)) {
      fit$full.sp[sp_idxs] <- value
    }
    if (!is.null(sp_zero)) {
      attr(fit, "projpred_sp_zero") <- sp_zero
    }
    fit
  }
  if (inherits(prj$outdmin[[1]], "gamm4")) {
    prj$outdmin[[1]]$gam <- set_sp(prj$outdmin[[1]]$gam)
  } else {
    prj$outdmin[[1]] <- set_sp(prj$outdmin[[1]])
  }
  prj
}

# Checks `m` (from as.matrix() after prj_set_sp()) against `m_ref` (from
# as.matrix() before it): the SD columns `zero_nms` of the first draw are
# exactly 0, and the other values do not change (up to rounding).
expect_sds_zero <- function(m, m_ref, zero_nms, info = NULL) {
  expect_identical(unname(m[1, zero_nms]), rep(0, length(zero_nms)),
                   info = info)
  m_ref[1, zero_nms] <- 0
  expect_equal(m, m_ref, tolerance = 1e-10, info = info)
}

test_that("as.matrix.projection() gives smooth terms in the brms basis", {
  skip_on_cran()
  skip_if_not_installed("brms")
  fml <- y ~ s(x) + t2(z, w) + v
  fit <- brmsfit_sb(fml)
  # With observation weights:
  prj <- prj_sb(fit, fml, c("s(x)", "t2(z, w)", "v"), wcol = "wt",
                ndraws = ndr_sb)
  expect_warning(m <- as.matrix(prj), NA)
  X_sm <- brms_basis_sb(fit)
  sd_nms <- c("sds_sx_1", paste0("sds_t2zw_", 1:3))
  expect_setequal(colnames(m), c("b_Intercept", "b_v", colnames(X_sm), sd_nms,
                                 "sigma"))
  X_par <- cbind(b_Intercept = 1, b_v = dat_sb$v)
  expect_lp_rebuilt(m, prj, X_par, X_sm, info = "brms")
  blocks <- brms_blocks_sb(X_sm)
  expect_setequal(names(blocks), sd_nms)
  expect_sds_reproduce_fit(m, prj, X_par, X_sm, blocks, info = "brms")

  # A submodel with a subset of the smooth terms:
  prj_x <- prj_sb(fit, fml, "s(x)", ndraws = ndr_sb)
  m_x <- as.matrix(prj_x)
  expect_setequal(colnames(m_x),
                  c("b_Intercept", "bs_sx_1", "sds_sx_1",
                    grep("^s_sx_1\\[", colnames(X_sm), value = TRUE),
                    "sigma"))
  expect_lp_rebuilt(m_x, prj_x, cbind(b_Intercept = rep(1, n_sb)), X_sm,
                    info = "brms, s(x)")

  # Clustered projection. The seed fixes the clusters: for some other
  # clusters, one fit does not penalize `s(x)`, and as.matrix() then gives the
  # warning about SD values that are not identified.
  prj_cl <- prj_sb(fit, fml, c("s(x)", "t2(z, w)", "v"), nclusters = 3,
                   seed = 7)
  expect_warning(m_cl <- as.matrix(prj_cl, allow_nonconst_wdraws_prj = TRUE),
                 NA)
  expect_identical(colnames(m_cl), colnames(m))
  expect_lp_rebuilt(m_cl, prj_cl, X_par, X_sm, info = "brms, clusters",
                    allow_nonconst_wdraws_prj = TRUE)

  # With `nm_scheme = "rstanarm"`, a brmsfit gives no basis:
  expect_warning(m_r <- as.matrix(prj, nm_scheme = "rstanarm"),
                 "does not give the bases of the smooth terms")
  expect_all_true_tst(c("s(x).1", "t2(z,w).1") %in% colnames(m_r))
})

# Checks the SD columns of the fits on the fixed basis: for each SD block,
# the root mean square of the coefficients of the block in each draw.
expect_sds_coef <- function(m, blocks, info) {
  for (sd_nm in names(blocks)) {
    expect_equal(unname(m[, sd_nm]),
                 sqrt(rowMeans(m[, blocks[[sd_nm]], drop = FALSE]^2)),
                 tolerance = 1e-12, info = paste(info, sd_nm))
  }
  expect_false(anyNA(m[, names(blocks)]), info = info)
}

test_that(paste(
  "as.matrix.projection() gives the fits on the fixed basis in the brms and",
  "the rstanarm basis, with SDs from the coefficients"
), {
  skip_on_cran()
  skip_if_not_installed("brms")
  fml <- y ~ s(x) + t2(z, w) + v
  fit <- brmsfit_sb(fml)
  X_sm <- brms_basis_sb(fit)
  X_par <- cbind(b_Intercept = 1, b_v = dat_sb$v)
  blocks <- brms_blocks_sb(X_sm)
  for (trms in list(c("s(x)", "t2(z, w)", "v"), c("s(x)", "v"))) {
    info <- paste("brms,", paste(trms, collapse = " + "))
    prj <- prj_sb(fit, fml, trms, wcol = "wt", ndraws = ndr_sb,
                  fixed_basis = TRUE)
    expect_s3_class(prj$outdmin[[1]], "subfit_smooth")
    expect_warning(m <- as.matrix(prj), NA, info = info)
    blk <- blocks[names(blocks) %in% colnames(m)]
    expect_length(blk, if (length(trms) == 3) 4 else 1)
    expect_lp_rebuilt(m, prj, X_par, X_sm, info = info)
    expect_sds_coef(m, blk, info = info)
    # The SDs vary over the draws:
    expect_gt(sd(m[, names(blk)[1]]), 0)
  }

  fit_r <- stanreg_sb(fml)
  X <- fit_r$x
  prj_r <- prj_sb(fit_r, fml, c("s(x)", "t2(z, w)", "v"), ndraws = ndr_sb,
                  fixed_basis = TRUE)
  expect_warning(m_r <- as.matrix(prj_r), NA)
  # All blocks of the reference model fit get an SD column, also the null
  # spaces (unlike the fits of mgcv::gam(), which do not penalize them):
  sd_nms <- paste0("smooth_sd[", names(fit_r$jam$sp), "]")
  expect_setequal(colnames(m_r), c(colnames(X), sd_nms, "sigma"))
  X_par_r <- X[, c("(Intercept)", "v")]
  expect_lp_rebuilt(m_r, prj_r, X_par_r,
                    X[, setdiff(colnames(X), colnames(X_par_r))],
                    info = "rstanarm")
  blocks_r <- list()
  sp_i <- 0L
  for (sm in fit_r$jam$smooth) {
    col_i <- sm$first.para - 1L
    for (r in sm$rank) {
      sp_i <- sp_i + 1L
      blocks_r[[paste0("smooth_sd[", names(fit_r$jam$sp)[sp_i], "]")]] <-
        colnames(X)[col_i + seq_len(r)]
      col_i <- col_i + r
    }
  }
  expect_sds_coef(m_r, blocks_r[sd_nms], info = "rstanarm")
})

test_that(paste(
  "a smoothing parameter at the value for a variance component of 0 gives an",
  "SD of 0, only for its block"
), {
  skip_on_cran()
  skip_if_not_installed("brms")
  fml <- y ~ s(x) + t2(z, w) + v
  fit <- brmsfit_sb(fml)
  prj <- prj_sb(fit, fml, c("s(x)", "t2(z, w)", "v"), ndraws = ndr_sb)
  m <- as.matrix(prj)
  sd_nms <- c("sds_sx_1", paste0("sds_t2zw_", 1:3))
  expect_false(anyNA(m[1, sd_nms]))
  expect_all_true_tst(m[1, sd_nms] > 0)
  # Each penalty of the t2() term in turn (the smoothing parameters are set
  # in the fit, so the result does not depend on the estimated ones):
  sp_idxs <- with(prj$outdmin[[1]]$smooth[[2]], first.sp:last.sp)
  zero_nms <- character()
  for (k in sp_idxs) {
    m_k <- as.matrix(prj_set_sp(prj, k, sp_zero = 1e10))
    is_zero <- m_k[1, sd_nms] == 0
    expect_identical(sum(is_zero), 1L, info = paste("penalty", k))
    expect_sds_zero(m_k, m, sd_nms[is_zero], info = paste("penalty", k))
    zero_nms <- c(zero_nms, sd_nms[is_zero])
  }
  expect_setequal(zero_nms, paste0("sds_t2zw_", 1:3))
  # Not an SD of 0: the same value without the attribute, and a larger
  # smoothing parameter than the value of the attribute:
  m_no <- as.matrix(prj_set_sp(prj, sp_idxs[1]))
  expect_all_true_tst(m_no[1, sd_nms] > 0)
  m_gt <- as.matrix(prj_set_sp(prj, sp_idxs[1], value = 2e10, sp_zero = 1e10))
  expect_all_true_tst(m_gt[1, sd_nms] > 0)
})

test_that(paste(
  "as.matrix.projection() gives smooth terms in the rstanarm basis, without",
  "the SD of the null space"
), {
  skip_on_cran()
  fml <- y ~ s(x) + t2(z, w) + v
  fit <- stanreg_sb(fml)
  sd_nms <- paste0("smooth_sd[", c("s(x)1", "t2(z,w)rr", "t2(z,w)nr",
                                   "t2(z,w)rn"), "]")
  X <- fit$x
  X_par <- X[, c("(Intercept)", "v")]
  X_sm <- X[, setdiff(colnames(X), colnames(X_par))]
  blocks <- stanreg_blocks_sb(fit)[sd_nms]
  for (fam_nm in c("gaussian", "binomial")) {
    if (fam_nm == "gaussian") {
      prj <- prj_sb(fit, fml, c("s(x)", "t2(z, w)", "v"), ndraws = ndr_sb)
    } else {
      fml_b <- yb ~ s(x) + t2(z, w) + v
      prj <- prj_sb(fit, fml_b, c("s(x)", "t2(z, w)", "v"),
                    family = binomial(), wcol = "tr", ndraws = ndr_sb)
    }
    expect_warning(m <- as.matrix(prj), NA, info = fam_nm)
    expect_setequal(colnames(m),
                    c(colnames(X), sd_nms,
                      if (fam_nm == "gaussian") "sigma"))
    expect_lp_rebuilt(m, prj, X_par, X_sm, info = fam_nm)
    expect_sds_reproduce_fit(m, prj, X_par, X_sm, blocks, info = fam_nm)
  }
})

test_that(paste(
  "as.matrix.projection() gives smooth terms with the arguments `k` and `bs`",
  "in the brms basis and in the rstanarm basis"
), {
  skip_on_cran()
  # For each formula: the numbers of brms `s_*` coefficients per SD parameter
  # and the rstanarm SD parameters that the submodel has.
  cases <- list(
    list(fml = y ~ s(x, k = 5) + s(z, bs = "cr") + v,
         n_s_brms = c(sds_sx_1 = 3L, sds_sz_1 = 8L),
         sd_nms_rstanarm = c("s(x)1", "s(z)1")),
    list(fml = y ~ s(x, bs = "ps", k = 6) + t2(z, w, k = c(3, 4)) + v,
         n_s_brms = c(sds_sx_1 = 4L, sds_t2zw_1 = 2L, sds_t2zw_2 = 4L,
                      sds_t2zw_3 = 2L),
         sd_nms_rstanarm = c("s(x)1", "t2(z,w)rr", "t2(z,w)nr", "t2(z,w)rn"))
  )
  for (case in cases) {
    fml <- case$fml
    trms <- labels(terms(fml))
    info <- paste(trms, collapse = " + ")
    expect_true(any(grepl("k = ", trms)) && any(grepl("bs = ", trms)),
                info = info)
    if (requireNamespace("brms", quietly = TRUE)) {
      fit <- brmsfit_sb(fml)
      prj <- prj_sb(fit, fml, trms, ndraws = ndr_sb)
      expect_warning(m <- as.matrix(prj), NA, info = info)
      X_sm <- brms_basis_sb(fit)
      blocks <- brms_blocks_sb(X_sm)
      expect_identical(lengths(blocks)[names(case$n_s_brms)], case$n_s_brms,
                       info = info)
      expect_setequal(colnames(m), c("b_Intercept", "b_v", colnames(X_sm),
                                     names(case$n_s_brms), "sigma"))
      X_par <- cbind(b_Intercept = 1, b_v = dat_sb$v)
      expect_lp_rebuilt(m, prj, X_par, X_sm, info = paste("brms,", info))
      expect_sds_reproduce_fit(m, prj, X_par, X_sm, blocks,
                               info = paste("brms,", info))
    }
    fit_r <- stanreg_sb(fml)
    prj_r <- prj_sb(fit_r, fml, trms, ndraws = ndr_sb)
    expect_warning(m_r <- as.matrix(prj_r), NA, info = info)
    X <- fit_r$x
    sd_nms_r <- paste0("smooth_sd[", case$sd_nms_rstanarm, "]")
    expect_setequal(colnames(m_r), c(colnames(X), sd_nms_r, "sigma"))
    X_par_r <- X[, c("(Intercept)", "v")]
    X_sm_r <- X[, setdiff(colnames(X), colnames(X_par_r))]
    expect_lp_rebuilt(m_r, prj_r, X_par_r, X_sm_r,
                      info = paste("rstanarm,", info))
    expect_sds_reproduce_fit(m_r, prj_r, X_par_r, X_sm_r,
                             stanreg_blocks_sb(fit_r)[sd_nms_r],
                             info = paste("rstanarm,", info))
  }
})

test_that(paste(
  "as.matrix.projection() gives the fits on the fixed basis of smooth terms",
  "with `k` and `bs` in the brms basis and in the rstanarm basis"
), {
  skip_on_cran()
  fmls <- list(y ~ s(x, k = 5) + s(z, bs = "cr") + v,
               y ~ s(x, bs = "ps", k = 6) + t2(z, w, k = c(3, 4)) + v)
  for (fml in fmls) {
    trms <- labels(terms(fml))
    info <- paste(trms, collapse = " + ")
    if (requireNamespace("brms", quietly = TRUE)) {
      fit <- brmsfit_sb(fml)
      prj <- prj_sb(fit, fml, trms, ndraws = ndr_sb, fixed_basis = TRUE)
      expect_s3_class(prj$outdmin[[1]], "subfit_smooth")
      expect_warning(m <- as.matrix(prj), NA, info = info)
      X_sm <- brms_basis_sb(fit)
      blocks <- brms_blocks_sb(X_sm)
      expect_setequal(colnames(m), c("b_Intercept", "b_v", colnames(X_sm),
                                     names(blocks), "sigma"))
      expect_lp_rebuilt(m, prj, cbind(b_Intercept = 1, b_v = dat_sb$v), X_sm,
                        info = paste("brms,", info))
      expect_sds_coef(m, blocks, info = paste("brms,", info))
    }
    fit_r <- stanreg_sb(fml)
    prj_r <- prj_sb(fit_r, fml, trms, ndraws = ndr_sb, fixed_basis = TRUE)
    expect_s3_class(prj_r$outdmin[[1]], "subfit_smooth")
    expect_warning(m_r <- as.matrix(prj_r), NA, info = info)
    X <- fit_r$x
    # All blocks get an SD column, also the null spaces:
    blocks_r <- stanreg_blocks_sb(fit_r)
    expect_setequal(colnames(m_r), c(colnames(X), names(blocks_r), "sigma"))
    X_par_r <- X[, c("(Intercept)", "v")]
    expect_lp_rebuilt(m_r, prj_r, X_par_r,
                      X[, setdiff(colnames(X), colnames(X_par_r))],
                      info = paste("rstanarm,", info))
    expect_sds_coef(m_r, blocks_r, info = paste("rstanarm,", info))
  }
})

test_that(paste(
  "smooth_sds() gives no warning for a block without a penalty whose penalty",
  "factor is negative from rounding"
), {
  n <- 20L
  idx <- seq_len(n)
  # The target basis is the basis of the setup. Block 1 (two columns) has a
  # penalty. Block 2 has none: its factor is a small negative number, as the
  # rounding of the change of basis can give (for example for the null space
  # of a "cr" basis in the rstanarm basis).
  B <- cbind(sin(idx), cos(2 * idx), idx / n)
  setup <- list(
    X = cbind(1, B),
    smooth = list(list(first.para = 2L, last.para = 4L, first.sp = 1L,
                       last.sp = 1L)),
    S = list(diag(c(1, 1, -1e-14))),
    off = 2L
  )
  tgt <- list(B = B, blk = c(1L, 1L, 2L), sd_nms = c("sd_1", "sd_2"))
  fits <- list(list(sp = 1e11, sig2 = 0.5, weights = rep(1, n)))
  expect_warning(
    out <- smooth_sds(setup, j = 1L, fits = fits, qr_B1 = qr(cbind(1, B)),
                      tgt = tgt, tol = 1e-8),
    NA
  )
  expect_null(out$problem)
  expect_identical(dimnames(out$sds), list(NULL, "sd_1"))
  expect_equal(unname(drop(out$sds)), sqrt(0.5 / 1e11), tolerance = 1e-10)
})

test_that(paste(
  "as.matrix.projection() keeps the mgcv basis with a warning if the",
  "reference model fit has another `k` than the submodel"
), {
  fit <- stanreg_sb(y ~ s(x, k = 5) + v)
  fml <- y ~ s(x, k = 8) + v
  prj <- prj_sb(fit, fml, c("s(x, k = 8)", "v"), ndraws = ndr_sb)
  expect_warning(m <- as.matrix(prj), "does not match a smooth term")
  expect_true("s(x).7" %in% colnames(m))
})

test_that(paste(
  "as.matrix.projection() leaves out the SD columns of a smooth term that",
  "overlaps another one"
), {
  skip_if_not_installed("brms")
  fml <- y ~ s(x) + t2(x, z)
  fit <- brmsfit_sb(fml)
  prj <- prj_sb(fit, fml, c("s(x)", "t2(x, z)"), ndraws = ndr_sb)
  expect_warning(m <- as.matrix(prj), "fewer basis functions")
  expect_true("sds_sx_1" %in% colnames(m))
  expect_false(any(grepl("^sds_t2xz", colnames(m))))
  expect_lp_rebuilt(m, prj, cbind(b_Intercept = rep(1, n_sb)),
                    brms_basis_sb(fit), info = "overlap")
})

test_that(paste(
  "as.matrix.projection() gives `NA` SDs if the submodel reproduces the",
  "reference model exactly"
), {
  skip_on_cran()
  skip_if_not_installed("brms")
  fml <- y ~ s(x)
  fit <- brmsfit_sb(fml)
  X_sm <- brms_basis_sb(fit)
  # Reference draws in the span of the submodel basis:
  eta_span <- sapply(seq_len(ndr_sb), function(s) {
    drop(cbind(1, X_sm) %*% (0.3 * sin(s * seq_len(ncol(X_sm) + 1L))))
  })
  prj <- prj_sb(fit, fml, "s(x)", eta_draws = eta_span, ndraws = ndr_sb)
  expect_warning(m <- as.matrix(prj),
                 paste("not identified in", ndr_sb, "of", ndr_sb))
  expect_all_true_tst(is.na(m[, "sds_sx_1"]))
  expect_lp_rebuilt(m, prj, cbind(b_Intercept = rep(1, n_sb)), X_sm,
                    info = "span")
})

test_that(paste(
  "as.matrix.projection() keeps the mgcv basis with a warning if the bases do",
  "not match"
), {
  skip_on_cran()
  skip_if_not_installed("brms")
  fml <- y ~ s(x)
  fit <- brmsfit_sb(fml)
  # The reference model data in another order than the data of the fit:
  dat_rev <- dat_sb[rev(idx_sb), ]
  prj <- prj_sb(fit, fml, "s(x)", data = dat_rev,
                eta_draws = eta_draws_sb[rev(idx_sb), ], ndraws = ndr_sb)
  expect_warning(m <- as.matrix(prj), "does not match a smooth term")
  expect_true("b_s(x).1" %in% colnames(m))
})

test_that(paste(
  "as.matrix.projection() keeps the mgcv basis without a warning for a",
  "custom reference model fit and the default `nm_scheme`"
), {
  fml <- y ~ s(x) + v
  prj <- prj_sb(structure(list(), class = "custom_fit_sb"), fml,
                c("s(x)", "v"), ndraws = ndr_sb)
  expect_warning(m <- as.matrix(prj), NA)
  expect_identical(colnames(m),
                   c(names(coef(prj$outdmin[[1]])), "sigma"))
  expect_warning(as.matrix(prj, nm_scheme = "brms"),
                 "does not give the bases of the smooth terms")
})

test_that(paste(
  "as.matrix.projection() gives the smooth and the group-level terms of GAMM",
  "submodels in the brms basis"
), {
  skip_on_cran()
  skip_if_not_installed("brms")
  skip_if_not_installed("gamm4")
  # The known warnings of the multilevel projections and of lme4:
  prj_gamm <- function(...) {
    withCallingHandlers(prj_sb(...), warning = function(w) {
      if (grepl(paste("issue #323|can be near zero|might not have converged",
                      "failed to converge", sep = "|"),
                conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    })
  }
  # The SDs from as.matrix() agree with the SDs of the lme4 part, element by
  # element: relatively for an SD above 1, absolutely below. An SD at the
  # boundary is exactly 0 in both:
  expect_sds_lme4 <- function(act, exp, info) {
    expect_identical(length(act), length(exp), info = info)
    expect_lt(max(abs(act - exp) / pmax(abs(exp), 1)), 1e-6, label = info)
    expect_identical(act[exp == 0], exp[exp == 0], info = info)
  }
  fml <- y ~ s(x) + v + (1 | g)
  fit <- brmsfit_sb(fml)
  X_sm <- brms_basis_sb(fit)
  r_nms <- paste0("r_g[", levels(dat_sb$g), ",Intercept]")
  Z_g <- outer(as.integer(dat_sb$g), seq_len(nlevels(dat_sb$g)), "==") * 1
  colnames(Z_g) <- r_nms
  X_par <- cbind(b_Intercept = 1, b_v = dat_sb$v, Z_g)
  for (fam_nm in c("gaussian", "binomial")) {
    if (fam_nm == "gaussian") {
      prj <- prj_gamm(fit, fml, c("s(x)", "v", "(1 | g)"),
                    eta_draws = eta_draws_g_sb, ndraws = ndr_sb)
    } else {
      prj <- prj_gamm(fit, update(fml, yb ~ .), c("s(x)", "v", "(1 | g)"),
                    family = binomial(), wcol = "tr",
                    eta_draws = eta_draws_g_sb, ndraws = ndr_sb)
    }
    expect_s3_class(prj$outdmin[[1]], "gamm4")
    expect_warning(m <- as.matrix(prj), NA, info = fam_nm)
    expect_setequal(colnames(m),
                    c("b_Intercept", "b_v", colnames(X_sm), "sds_sx_1",
                      "sd_g__Intercept", r_nms,
                      if (fam_nm == "gaussian") "sigma"))
    expect_lp_rebuilt(m, prj, X_par, X_sm, info = fam_nm)
    # The group SD and the smooth SD are those of the lme4 part of the fits
    # (the smooth term is the variance component `Xr` there):
    sds_mer <- t(vapply(prj$outdmin, function(fit_s) {
      vc <- lme4::VarCorr(fit_s$mer)
      c(attr(vc$g, "stddev"), attr(vc$Xr, "stddev"))
    }, numeric(2)))
    expect_equal(unname(m[, "sd_g__Intercept"]), unname(sds_mer[, 1]),
                 tolerance = 1e-10, info = fam_nm)
    expect_sds_lme4(unname(m[, "sds_sx_1"]), unname(sds_mer[, 2]),
                    info = fam_nm)
    # as_draws_matrix() gives the same draws:
    expect_identical(unclass(posterior::as_draws_matrix(prj))[, colnames(m)],
                     unclass(posterior::as_draws_matrix(m))[, colnames(m)],
                     info = fam_nm)
  }

  # A t2() term (several variance components in the lme4 part):
  fml_t2 <- y ~ s(x) + t2(z, w) + v + (1 | g)
  fit_t2 <- brmsfit_sb(fml_t2)
  prj_t2 <- prj_gamm(fit_t2, fml_t2, c("s(x)", "t2(z, w)", "v", "(1 | g)"),
                   eta_draws = eta_draws_g_sb, ndraws = ndr_sb)
  expect_warning(m_t2 <- as.matrix(prj_t2), NA)
  X_sm_t2 <- brms_basis_sb(fit_t2)
  expect_setequal(colnames(m_t2),
                  c("b_Intercept", "b_v", colnames(X_sm_t2), "sds_sx_1",
                    paste0("sds_t2zw_", 1:3), "sd_g__Intercept", r_nms,
                    "sigma"))
  expect_lp_rebuilt(m_t2, prj_t2, X_par, X_sm_t2, info = "t2")
  # The SDs of each smooth term are those of its variance components in the
  # lme4 part (`lmer.name`; compared as sets, because the order of the
  # penalties of a t2() term can differ):
  for (s in seq_along(prj_t2$outdmin)) {
    fit_s <- prj_t2$outdmin[[s]]
    vc <- lme4::VarCorr(fit_s$mer)
    sm <- fit_s$gam$smooth
    sd_lme4 <- lapply(sm, function(sm_j) {
      vapply(sm_j$lmer.name, function(nm) attr(vc[[nm]], "stddev"),
             numeric(1))
    })
    # A variance component of 0 (if lme4 gives one) has the smoothing
    # parameter that as.matrix() takes as an SD of 0:
    sp_at_zero <- unname(fit_s$gam$sp[unlist(sd_lme4) == 0])
    expect_identical(sp_at_zero, rep(1e10, length(sp_at_zero)),
                     info = paste("t2, draw", s))
    expect_sds_lme4(unname(m_t2[s, "sds_sx_1"]), unname(sd_lme4[[1]]),
                    info = paste("t2, draw", s))
    expect_sds_lme4(sort(unname(m_t2[s, paste0("sds_t2zw_", 1:3)]),
                         na.last = TRUE),
                    sort(unname(sd_lme4[[2]]), na.last = TRUE),
                    info = paste("t2, draw", s))
  }
  # gamm4::gamm4() sets the smoothing parameter of a variance component of 0
  # to 1e10. as.matrix() gives an SD of exactly 0 for this value. Here, all
  # smoothing parameters of the t2() term of the first fit get this value, so
  # the zeros do not depend on the optimizer of lme4:
  sp_idxs_t2 <- with(prj_t2$outdmin[[1]]$gam$smooth[[2]], first.sp:last.sp)
  expect_sds_zero(as.matrix(prj_set_sp(prj_t2, sp_idxs_t2)), m_t2,
                  paste0("sds_t2zw_", 1:3))

  # rstanarm naming (a stan_gamm4() fit without Stan; the group-level term
  # is only in the reference model formula of the projection):
  fit_r <- stanreg_sb(y ~ s(x) + v)
  prj_r <- prj_gamm(fit_r, fml, c("s(x)", "v", "(1 | g)"),
                    eta_draws = eta_draws_g_sb, ndraws = ndr_sb)
  expect_warning(m_r <- as.matrix(prj_r), NA)
  b_nms <- paste0("b[(Intercept) g:", levels(dat_sb$g), "]")
  expect_setequal(colnames(m_r),
                  c(colnames(fit_r$x), "smooth_sd[s(x)1]",
                    "Sigma[g:(Intercept),(Intercept)]", b_nms, "sigma"))
  vc_r <- t(vapply(prj_r$outdmin, function(fit_s) {
    vc <- lme4::VarCorr(fit_s$mer)
    c(vc$g[1, 1], attr(vc$Xr, "stddev"))
  }, numeric(2)))
  # The variance (not the SD) of the group-level intercepts:
  expect_equal(unname(m_r[, "Sigma[g:(Intercept),(Intercept)]"]),
               unname(vc_r[, 1]), tolerance = 1e-10)
  expect_sds_lme4(unname(m_r[, "smooth_sd[s(x)1]"]), unname(vc_r[, 2]),
                  info = "rstanarm")
  Z_g_r <- Z_g
  colnames(Z_g_r) <- b_nms
  X_r <- fit_r$x
  expect_lp_rebuilt(m_r, prj_r, cbind(X_r[, c("(Intercept)", "v")], Z_g_r),
                    X_r[, setdiff(colnames(X_r), c("(Intercept)", "v"))],
                    info = "rstanarm")

  # Without group-level effects in the predictions (only the group SDs):
  opts_old <- options(projpred.mlvl_pred_new = TRUE)
  on.exit(options(opts_old), add = TRUE)
  m_new <- as.matrix(prj)
  expect_false(any(grepl("^r_", colnames(m_new))))
  expect_true("sd_g__Intercept" %in% colnames(m_new))
  m_new_r <- as.matrix(prj_r)
  expect_false(any(grepl("^b\\[", colnames(m_new_r))))
  expect_true("Sigma[g:(Intercept),(Intercept)]" %in% colnames(m_new_r))
})

test_that(paste(
  "as.matrix.projection() gives the smooth and the group-level terms of the",
  "Gaussian GAMM submodel fits on the fixed basis in the brms basis"
), {
  skip_if_not_installed("brms")
  fml <- y ~ s(x) + v + (1 | g)
  fit <- brmsfit_sb(fml)
  X_sm <- brms_basis_sb(fit)
  r_nms <- paste0("r_g[", levels(dat_sb$g), ",Intercept]")
  Z_g <- outer(as.integer(dat_sb$g), seq_len(nlevels(dat_sb$g)), "==") * 1
  colnames(Z_g) <- r_nms
  X_par <- cbind(b_Intercept = 1, b_v = dat_sb$v, Z_g)
  prj <- withCallingHandlers(
    prj_sb(fit, fml, c("s(x)", "v", "(1 | g)"), eta_draws = eta_draws_g_sb,
           ndraws = ndr_sb, fixed_basis = TRUE),
    warning = function(w) {
      if (grepl("issue #323", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
  expect_s3_class(prj$outdmin[[1]], "projpred_gamm_fixed")
  expect_warning(m <- as.matrix(prj), NA)
  expect_setequal(colnames(m),
                  c("b_Intercept", "b_v", colnames(X_sm), "sds_sx_1",
                    "sd_g__Intercept", r_nms, "sigma"))
  expect_lp_rebuilt(m, prj, X_par, X_sm, info = "gamm_fixed")
  expect_equal(unname(m[, "sd_g__Intercept"]),
               unname(vapply(prj$outdmin, function(f) f$sd[["g"]],
                             numeric(1))),
               tolerance = 1e-12)
})

test_that(paste(
  "as.matrix.projection() gives the root mean squares of the coefficients as",
  "the smooth SDs of the gamm4 fits at one relative covariance factor"
), {
  skip_on_cran()
  skip_if_not_installed("brms")
  skip_if_not_installed("gamm4")
  fml <- y ~ s(x) + v + (v | g)
  fit <- brmsfit_sb(fml)
  prj <- suppressWarnings(prj_sb(
    fit, fml, c("s(x)", "v", "(v | g)"), eta_draws = eta_draws_g_sb,
    ndraws = ndr_sb, fixed_basis = TRUE
  ))
  expect_s3_class(prj$outdmin[[1]], "gamm4")
  expect_false(is.null(prj$outdmin[[1]]$projpred_vc))
  m <- as.matrix(prj)
  cols_s <- grep("^s_sx_1\\[", colnames(m))
  expect_gt(length(cols_s), 1)
  expect_equal(unname(m[, "sds_sx_1"]), unname(sqrt(rowMeans(m[, cols_s]^2))),
               tolerance = 1e-10)
})

test_that(paste(
  "as.matrix.projection() maps the smooth terms if the reference model data",
  "is a model frame"
), {
  skip_on_cran()
  # (As the data of a rstanarm::stan_gamm4() fit with argument `random`.)
  dat_mf <- model.frame(y ~ x + v, data = dat_sb)
  fml <- y ~ s(x) + v
  fit <- stanreg_sb(fml)
  prj <- prj_sb(fit, fml, c("s(x)", "v"), data = dat_mf, ndraws = ndr_sb)
  expect_false(is.null(attr(prj$refmodel$fetch_data(), "terms")))
  expect_warning(m <- as.matrix(prj), NA)
  expect_true("smooth_sd[s(x)1]" %in% colnames(m))
  X <- fit$x
  expect_lp_rebuilt(m, prj, X[, c("(Intercept)", "v")],
                    X[, setdiff(colnames(X), c("(Intercept)", "v"))],
                    info = "model frame")
})

test_that("brms_rename() renames as brms does", {
  expect_identical(brms_rename(c("s(x)", "t2(x,z)", "s(x.1)", "I(x^2)")),
                   c("sx", "t2xz", "sx.1", "IxE2"))
})

# The formula, the predictor terms and the levels of the tests of smooth terms
# with a factor `by` variable:
fml_by_sb <- y ~ id + s(x, by = id) + v
trms_by_sb <- c("id", "s(x, by = id)", "v")
lvls_by_sb <- c("a", "b", "c")

test_that(paste(
  "as.matrix.projection() gives smooth terms with a factor `by` variable in",
  "the brms basis, one smooth for each level"
), {
  skip_on_cran()
  skip_if_not_installed("brms")
  mm <- model.matrix(~ id + v, dat_sb)
  fit <- brmsfit_sb(fml_by_sb)
  X_sm <- brms_basis_sb(fit)
  X_par <- cbind(b_Intercept = 1, b_idb = mm[, "idb"], b_idc = mm[, "idc"],
                 b_v = dat_sb$v)
  sd_nms <- paste0("sds_sx:id", lvls_by_sb, "_1")
  blocks <- brms_blocks_sb(X_sm)
  expect_setequal(names(blocks), sd_nms)
  for (fixed in c(FALSE, TRUE)) {
    info <- paste("brms, fixed basis:", fixed)
    prj <- prj_sb(fit, fml_by_sb, trms_by_sb, ndraws = ndr_sb,
                  fixed_basis = fixed)
    expect_s3_class(prj$outdmin[[1]], if (fixed) "subfit_smooth" else "gam")
    expect_warning(m <- as.matrix(prj), NA)
    expect_setequal(colnames(m), c(colnames(X_par), colnames(X_sm), sd_nms,
                                   "sigma"))
    expect_lp_rebuilt(m, prj, X_par, X_sm, info = info)
    if (fixed) {
      expect_sds_coef(m, blocks, info = info)
    } else {
      expect_sds_reproduce_fit(m, prj, X_par, X_sm, blocks, info = info)
    }
  }
})

test_that(paste(
  "as.matrix.projection() gives smooth terms with a factor `by` variable in",
  "the rstanarm basis, one smooth for each level"
), {
  skip_on_cran()
  fit_r <- stanreg_sb(fml_by_sb)
  X_r <- fit_r$x
  par_r <- c("(Intercept)", "idb", "idc", "v")
  blocks_r <- stanreg_blocks_sb(fit_r)
  for (fixed in c(FALSE, TRUE)) {
    info <- paste("rstanarm, fixed basis:", fixed)
    prj_r <- prj_sb(fit_r, fml_by_sb, trms_by_sb, ndraws = ndr_sb,
                    fixed_basis = fixed)
    expect_s3_class(prj_r$outdmin[[1]],
                    if (fixed) "subfit_smooth" else "gam")
    expect_warning(m_r <- as.matrix(prj_r), NA)
    expect_true(all(setdiff(colnames(X_r), par_r) %in% colnames(m_r)),
                info = info)
    expect_true(all(paste0("smooth_sd[s(x):id", lvls_by_sb, "1]") %in%
                      colnames(m_r)), info = info)
    expect_lp_rebuilt(m_r, prj_r, X_r[, par_r],
                      X_r[, setdiff(colnames(X_r), par_r)], info = info)
    if (fixed) {
      # All blocks get an SD column, also the null spaces:
      expect_setequal(intersect(names(blocks_r), colnames(m_r)),
                      names(blocks_r))
      expect_sds_coef(m_r, blocks_r, info = info)
    }
  }
})

# The formula and the predictor terms of the tests of factor smooths:
fml_fs_sb <- y ~ s(x) + s(x, id, bs = "fs") + v
trms_fs_sb <- c("s(x)", "s(x, id, bs = \"fs\")", "v")

# as.matrix() of the projection `prj` with the mgcv::gam() fits of a factor
# smooth. The penalties of these fits can give the SDs of the blocks of the
# factor smooth in the reference model fit (`sds_expected = TRUE`), or
# as.matrix() leaves out these SD columns with a warning (`FALSE`; for these
# data, the jagam() basis of rstanarm). (The mgcv warning about the overlap
# of s(x) and the factor smooth is muffled.)
as_matrix_gam_fs_sb <- function(prj, sd_fs, info, sds_expected) {
  msgs <- character()
  m <- withCallingHandlers(as.matrix(prj), warning = function(w) {
    if (!grepl("repeated 1-d smooths", conditionMessage(w))) {
      msgs <<- c(msgs, conditionMessage(w))
    }
    invokeRestart("muffleWarning")
  })
  pen_warn <- grepl("`s(x,id)` of the submodel has penalties that do not",
                    msgs, fixed = TRUE)
  expect_true(all(pen_warn), info = info)
  expect_identical(any(pen_warn), !sds_expected, info = info)
  expect_identical(all(sd_fs %in% colnames(m)), sds_expected, info = info)
  return(m)
}

test_that(paste(
  "as.matrix.projection() gives factor smooths in the brms basis (the brms",
  "smooth has no `Xs` columns), with the SDs of the fits on the fixed basis"
), {
  skip_on_cran()
  skip_if_not_installed("brms")
  fit <- brmsfit_sb(fml_fs_sb)
  X_sm <- brms_basis_sb(fit)
  # brms_basis_sb() takes the labels from the `Xs` columns:
  colnames(X_sm) <- sub("^s_NA_", "s_sxid_", colnames(X_sm))
  X_par <- cbind(b_Intercept = 1, b_v = dat_sb$v)
  blocks <- brms_blocks_sb(X_sm)
  sd_fs <- paste0("sds_sxid_", 1:3)
  expect_true(all(sd_fs %in% names(blocks)))
  for (fixed in c(TRUE, FALSE)) {
    info <- paste("brms, fixed basis:", fixed)
    prj <- suppressWarnings(prj_sb(fit, fml_fs_sb, trms_fs_sb,
                                   ndraws = ndr_sb, fixed_basis = fixed))
    if (fixed) {
      expect_warning(m <- as.matrix(prj), NA)
      expect_setequal(colnames(m), c(colnames(X_par), colnames(X_sm),
                                     names(blocks), "sigma"))
      expect_sds_coef(m, blocks, info = info)
    } else {
      m <- as_matrix_gam_fs_sb(prj, sd_fs, info = info, sds_expected = TRUE)
      expect_sds_reproduce_fit(m, prj, X_par, X_sm, blocks, info = info)
    }
    expect_lp_rebuilt(m, prj, X_par, X_sm, info = info)
  }
})

test_that(paste(
  "as.matrix.projection() gives factor smooths in the rstanarm basis, with",
  "the SDs of the fits on the fixed basis"
), {
  skip_on_cran()
  # (mgcv::jagam() warns about the overlap of s(x) and the factor smooth.)
  fit_r <- withCallingHandlers(stanreg_sb(fml_fs_sb), warning = function(w) {
    if (grepl("repeated 1-d smooths", conditionMessage(w))) {
      invokeRestart("muffleWarning")
    }
  })
  X_r <- fit_r$x
  par_r <- c("(Intercept)", "v")
  blocks_r <- stanreg_blocks_sb(fit_r)
  sd_fs <- grep("s(x,id)", names(blocks_r), fixed = TRUE, value = TRUE)
  expect_length(sd_fs, 3)
  for (fixed in c(TRUE, FALSE)) {
    info <- paste("rstanarm, fixed basis:", fixed)
    prj_r <- suppressWarnings(prj_sb(fit_r, fml_fs_sb, trms_fs_sb,
                                     ndraws = ndr_sb, fixed_basis = fixed))
    if (fixed) {
      expect_warning(m_r <- as.matrix(prj_r), NA)
      expect_setequal(intersect(names(blocks_r), colnames(m_r)),
                      names(blocks_r))
      expect_sds_coef(m_r, blocks_r, info = info)
    } else {
      m_r <- as_matrix_gam_fs_sb(prj_r, sd_fs, info = info,
                                 sds_expected = FALSE)
    }
    expect_lp_rebuilt(m_r, prj_r, X_r[, par_r],
                      X_r[, setdiff(colnames(X_r), par_r)], info = info)
  }
})

test_that(paste(
  "as.matrix.projection() gives factor smooths of GAMM submodels in the brms",
  "basis, with the SDs of the variance components of the lme4 part"
), {
  skip_if_not_installed("brms")
  skip_if_not_installed("gamm4")
  fml <- update(fml_fs_sb, . ~ . + (1 | g))
  fit <- brmsfit_sb(fml)
  X_sm <- brms_basis_sb(fit)
  colnames(X_sm) <- sub("^s_NA_", "s_sxid_", colnames(X_sm))
  r_nms <- paste0("r_g[", levels(dat_sb$g), ",Intercept]")
  Z_g <- outer(as.integer(dat_sb$g), seq_len(nlevels(dat_sb$g)), "==") * 1
  colnames(Z_g) <- r_nms
  X_par <- cbind(b_Intercept = 1, b_v = dat_sb$v, Z_g)
  prj <- withCallingHandlers(
    prj_sb(fit, fml, c(trms_fs_sb, "(1 | g)"), eta_draws = eta_draws_g_sb,
           ndraws = 5),
    warning = function(w) {
      if (grepl(paste("issue #323|can be near zero|might not have converged",
                      "failed to converge|repeated 1-d smooths",
                      "thrown by the current submodel fitter", sep = "|"),
                conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
  expect_s3_class(prj$outdmin[[1]], "gamm4")
  m <- withCallingHandlers(as.matrix(prj), warning = function(w) {
    if (grepl("repeated 1-d smooths", conditionMessage(w))) {
      invokeRestart("muffleWarning")
    }
  })
  sd_fs <- paste0("sds_sxid_", 1:3)
  expect_true(all(c("sds_sx_1", sd_fs, "sd_g__Intercept") %in% colnames(m)))
  expect_lp_rebuilt(m, prj, X_par, X_sm, info = "GAMM, fs")
  # The SDs of the factor smooth are those of its variance components in the
  # lme4 part (compared as sets, as for t2() terms):
  for (s in seq_along(prj$outdmin)) {
    fit_s <- prj$outdmin[[s]]
    vc <- lme4::VarCorr(fit_s$mer)
    sm_fs <- fit_s$gam$smooth[[2]]
    expect_identical(sm_fs$label, "s(x,id)")
    sd_lme4 <- vapply(sm_fs$lmer.name, function(nm) attr(vc[[nm]], "stddev"),
                      numeric(1))
    expect_equal(sort(unname(m[s, sd_fs])), sort(unname(sd_lme4)),
                 tolerance = 1e-6, info = paste("draw", s))
  }
})

test_that(paste(
  "as.matrix.projection() gives smooth terms with a factor `by` variable of",
  "the Gaussian GAMM submodel fits on the fixed basis in the brms and the",
  "rstanarm basis"
), {
  skip_on_cran()
  fml <- update(fml_by_sb, . ~ . + (1 | g))
  trms <- c(trms_by_sb, "(1 | g)")
  prj_gamm_fx <- function(fit) {
    prj <- withCallingHandlers(
      prj_sb(fit, fml, trms, eta_draws = eta_draws_g_sb, ndraws = 3,
             fixed_basis = TRUE),
      warning = function(w) {
        if (grepl("issue #323", conditionMessage(w))) {
          invokeRestart("muffleWarning")
        }
      }
    )
    expect_s3_class(prj$outdmin[[1]], "projpred_gamm_fixed")
    return(prj)
  }
  mm <- model.matrix(~ id + v, dat_sb)
  Z_g <- outer(as.integer(dat_sb$g), seq_len(nlevels(dat_sb$g)), "==") * 1

  if (requireNamespace("brms", quietly = TRUE)) {
    fit <- brmsfit_sb(fml)
    X_sm <- brms_basis_sb(fit)
    r_nms <- paste0("r_g[", levels(dat_sb$g), ",Intercept]")
    colnames(Z_g) <- r_nms
    X_par <- cbind(b_Intercept = 1, b_idb = mm[, "idb"], b_idc = mm[, "idc"],
                   b_v = dat_sb$v, Z_g)
    sd_nms <- paste0("sds_sx:id", lvls_by_sb, "_1")
    blocks <- brms_blocks_sb(X_sm)
    expect_setequal(names(blocks), sd_nms)
    prj <- prj_gamm_fx(fit)
    expect_warning(m <- as.matrix(prj), NA)
    expect_setequal(colnames(m),
                    c(setdiff(colnames(X_par), r_nms), colnames(X_sm), sd_nms,
                      "sd_g__Intercept", r_nms, "sigma"))
    expect_lp_rebuilt(m, prj, X_par, X_sm, info = "brms")
    expect_sds_coef(m, blocks, info = "brms")
    expect_equal(unname(m[, "sd_g__Intercept"]),
                 unname(vapply(prj$outdmin, function(f) f$sd[["g"]],
                               numeric(1))),
                 tolerance = 1e-12)
  }

  # (mgcv::jagam() fails for a formula with `(1 | g)`, and stan_gamm4() takes
  # the group-level terms in argument `random`. So the group-level term is only
  # in the reference model formula of the projection, and the columns `Z_g` of
  # the group levels are added to `X_r` below.)
  fit_r <- stanreg_sb(fml_by_sb)
  X_r <- fit_r$x
  par_r <- c("(Intercept)", "idb", "idc", "v")
  blocks_r <- stanreg_blocks_sb(fit_r)
  expect_true(all(paste0("smooth_sd[s(x):id", lvls_by_sb, "1]") %in%
                    names(blocks_r)))
  b_nms <- paste0("b[(Intercept) g:", levels(dat_sb$g), "]")
  colnames(Z_g) <- b_nms
  prj_r <- prj_gamm_fx(fit_r)
  expect_warning(m_r <- as.matrix(prj_r), NA)
  expect_setequal(colnames(m_r),
                  c(colnames(X_r), names(blocks_r),
                    "Sigma[g:(Intercept),(Intercept)]", b_nms, "sigma"))
  expect_lp_rebuilt(m_r, prj_r, cbind(X_r[, par_r], Z_g),
                    X_r[, setdiff(colnames(X_r), par_r)], info = "rstanarm")
  expect_sds_coef(m_r, blocks_r, info = "rstanarm")
})
