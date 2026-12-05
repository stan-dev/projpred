# Projected draws of smooth terms in the basis of the reference model fit
# ------------------------------------------------------------------------
#
# The additive submodels are fits on the fixed basis of divmin_smooth() or
# mgcv::gam() fits, both in bases of mgcv. brms and
# rstanarm use other bases for the same smooth terms: brms uses
# mgcv::smoothCon(absorb.cons = TRUE, modCon = 3, diagonal.penalty = TRUE) and
# mgcv::smooth2random(type = 2) (parameters `bs_*`, `s_*`, `sds_*`), rstanarm
# uses mgcv::jagam(diagonalize = TRUE) (parameters `s(x).1`, ...,
# `smooth_sd[...]`). Both bases span the same functions as the basis of mgcv
# (up to a constant, which goes into the intercept). A change of basis does not
# change a penalized fit, so as.matrix.projection() maps the coefficients of
# the submodel fits into the basis of the reference model fit:
#
# 1. B: the columns of the smooth term in the reference model fit (from
#    brms::standata() or the model matrix `x` of a `stanreg` fit), with column
#    blocks that have one SD parameter each.
# 2. The linear predictor of the smooth term in each draw (from
#    predict.gam(type = "lpmatrix")) is regressed on [1, B]. This gives the
#    coefficients in the target basis and a shift of the intercept. (A basis
#    that contains the constant, as that of a factor smooth, is regressed on B
#    alone, without a shift.)
# 3. The penalties hold in the basis of the setup of mgcv::gam() (`fit =
#    FALSE`), which can differ from the basis of predict.gam() (t2() terms).
#    With [1, B] T = X_setup, the penalty k in the target basis is
#    T^-T S_k T^-1. It must be c_bk * I on each block b and 0 elsewhere. Then
#    the SD of block b is sqrt(sig2 / kappa_b) with kappa_b = sum_k(sp_k *
#    c_bk), as in the mixed-model form of the smooth (prior N(0, SD^2 I) of the
#    coefficients of the block). A block without a penalty in the submodel (the
#    null space of a jagam() smooth) gets no SD column. If kappa_b is
#    negligible against the data information of the block (the fit does not
#    penalize the block, for example if the submodel reproduces the reference
#    model exactly), the SD is not identified and is `NA`. A smoothing
#    parameter equal to attribute `projpred_sp_zero` of the fit gives an SD of
#    0 for each block that its penalty acts on.
# For the fits on the fixed basis, step 3 is not used: the SD of a block is the
# root mean square of the coefficients of the block in the target basis, in
# each draw (smooth_sds_coef()). One smoothing parameter serves all draws
# there, so an SD from it would not vary over the draws.

# brms's default renaming of special characters in parameter names. Copied over
# from brms::rename() (brms 2.23.0) with the default `pattern` and
# `replacement`.
brms_rename <- function(x) {
  pattern <- c(" ", "(", ")", "[", "]", ",", "\"", "'", "?", "+", "-", "*",
               "/", "^", "=", "$")
  replacement <- c(rep("", 9), "P", "M", "MU", "D", "E", "EQ", "USD")
  for (i in seq_along(pattern)) {
    x <- gsub(pattern[i], replacement[i], x, fixed = TRUE)
  }
  return(x)
}

# The bases of the smooth terms of the reference model fit for naming scheme
# `nm_scheme`, or `NULL` if the fit does not give them. The output is a list
# with one element per smooth term, named by the key that smooth_key() gives
# for the mgcv smooth of the same term. Each element is a list with:
# * `B`: the basis matrix (one row per observation of the reference model
#   data);
# * `blk`: the block of each column of `B` (0 for columns without an SD
#   parameter);
# * `coef_nms`: the parameter name of each column of `B`;
# * `sd_nms`: the name of the SD parameter of each block 1, 2, ....
smooth_targets <- function(fit, nm_scheme) {
  if (nm_scheme == "brms" && inherits(fit, "brmsfit")) {
    return(smooth_targets_brms(fit))
  }
  if (nm_scheme == "rstanarm" && inherits(fit, "stanreg") &&
      !is.null(fit$jam) && !is.null(fit$x)) {
    return(smooth_targets_rstanarm(fit))
  }
  return(NULL)
}

# Only the smooth terms of the linear predictor `mu` of a univariate model
# (Stan data `Xs`, `Zs_<j>_<k>`). A smooth without `Xs` columns (a factor
# smooth, `bs = "fs"`) gets its label from brms_smooth_labels().
smooth_targets_brms <- function(fit) {
  sdata <- tryCatch(brms::standata(fit), error = function(e) NULL)
  Xs <- sdata[["Xs"]]
  smcols <- attr(Xs, "smcols")
  if (is.null(Xs) || is.null(smcols)) {
    return(NULL)
  }
  out <- list()
  labs_no_xs <- NULL
  for (j in seq_along(smcols)) {
    nb <- sdata[[paste0("nb_", j)]]
    if (is.null(nb)) {
      next
    }
    Xs_nms <- colnames(Xs)[smcols[[j]]]
    if (length(smcols[[j]])) {
      lab <- sub("_1$", "", Xs_nms[1])
    } else {
      # A smooth without unpenalized columns (a factor smooth, `bs = "fs"`):
      # the label from mgcv (see brms_smooth_labels()).
      labs_no_xs <- labs_no_xs %||% brms_smooth_labels(fit, Xs, smcols)
      if (!length(labs_no_xs)) {
        next
      }
      lab <- labs_no_xs[j]
    }
    Zs <- lapply(seq_len(nb), function(k) sdata[[paste0("Zs_", j, "_", k)]])
    if (any(vapply(Zs, is.null, logical(1)))) {
      next
    }
    nZs <- vapply(Zs, NCOL, integer(1))
    s_nms <- unlist(lapply(seq_len(nb), function(k) {
      paste0("s_", lab, "_", k, "[", seq_len(nZs[k]), "]")
    }))
    out[[lab]] <- list(
      B = unname(cbind(Xs[, smcols[[j]], drop = FALSE],
                       do.call(cbind, Zs))),
      blk = c(rep(0L, length(Xs_nms)), rep(seq_len(nb), nZs)),
      coef_nms = c(if (length(Xs_nms)) paste0("bs_", Xs_nms), s_nms),
      sd_nms = paste0("sds_", lab, "_", seq_len(nb))
    )
  }
  return(out)
}

# The labels (renamed as brms does) of the smooths of the brms fit `fit`, one
# for each element of `smcols` (attribute "smcols" of the Stan data `Xs`):
# brms builds the smooths of the smooth terms of its formula in their order,
# with mgcv::smoothCon() (one smooth for each level of a factor `by`
# variable). Returns `character(0)` if these labels do not match the labels
# of the smooths with `Xs` columns.
brms_smooth_labels <- function(fit, Xs, smcols) {
  fml <- tryCatch(fit$formula$formula, error = function(e) NULL)
  if (!inherits(fml, "formula")) {
    return(character(0))
  }
  trms <- tryCatch(labels(stats::terms(fml)), error = function(e) NULL)
  trms <- trms[vapply(trms, function(trm) {
    is_smooth_call(tryCatch(str2lang(trm), error = function(e) NULL))
  }, logical(1))]
  labs <- tryCatch(unlist(lapply(trms, function(trm) {
    spec <- eval(str2lang(trm), list(s = mgcv::s, t2 = mgcv::t2), baseenv())
    sms <- mgcv::smoothCon(spec, data = fit$data, absorb.cons = TRUE,
                           modCon = 3)
    vapply(sms, `[[`, character(1), "label")
  })), error = function(e) NULL)
  if (length(labs) != length(smcols)) {
    return(character(0))
  }
  labs <- brms_rename(labs)
  has_xs <- lengths(smcols) > 0
  labs_xs <- vapply(smcols[has_xs], function(cols) {
    sub("_1$", "", colnames(Xs)[cols[1]])
  }, character(1))
  if (!identical(unname(labs[has_xs]), unname(labs_xs))) {
    return(character(0))
  }
  return(labs)
}

smooth_targets_rstanarm <- function(fit) {
  X <- as.matrix(fit$x)
  sp_nms <- names(fit$jam$sp)
  out <- list()
  sp_start <- 1L
  for (sm in fit$jam$smooth) {
    nsp <- length(sm$rank)
    sp_idxs <- sp_start + seq_len(nsp) - 1L
    sp_start <- sp_start + nsp
    idxs <- sm$first.para:sm$last.para
    coef_nms <- fit$jam$term.names[idxs]
    if (sum(sm$rank) != length(idxs) || length(sp_nms) < max(sp_idxs) ||
        !all(coef_nms %in% colnames(X))) {
      next
    }
    out[[sm$label]] <- list(
      B = unname(X[, coef_nms, drop = FALSE]),
      blk = rep(seq_len(nsp), sm$rank),
      coef_nms = coef_nms,
      sd_nms = paste0("smooth_sd[", sp_nms[sp_idxs], "]")
    )
  }
  return(out)
}

# The key of an mgcv smooth for the lookup in the output of smooth_targets().
smooth_key <- function(sm, nm_scheme) {
  if (nm_scheme == "brms") {
    return(brms_rename(sm$label))
  }
  return(sm$label)
}

# Replace the columns of the smooth terms in `res` (the output of
# get_subparams() for the fits `fits`, one row per fit; `gam` fits or fits on
# the fixed basis of divmin_smooth()) by the parameters in the basis of the
# reference model fit. Each smooth term for which this is not possible keeps
# its columns in the basis of the submodel fit, with a warning. `refmodel` is
# the reference model object. `warn_no_basis`: give a warning if the
# reference model fit does not give the bases.
smooth_to_ref_basis <- function(res, fits, refmodel, nm_scheme, warn_no_basis) {
  # The fits on the fixed bases of divmin_smooth() and divmin_gamm_fixed():
  is_fixed <- inherits(fits[[1]], "subfit_smooth") ||
    inherits(fits[[1]], "projpred_gamm_fixed")
  basis_txt <- if (is_fixed) "the fixed basis of projpred" else "mgcv::gam()"
  warn_sub_basis <- function(reason) {
    warning(reason, " The columns of the smooth terms are the coefficients ",
            "in the basis of ", basis_txt, ".", call. = FALSE)
  }
  n_sm <- if (is_fixed) {
    length(fits[[1]]$design$smooths)
  } else {
    length(fits[[1]]$smooth)
  }
  if (!n_sm) {
    return(res)
  }
  targets <- smooth_targets(refmodel$fit, nm_scheme)
  if (is.null(targets)) {
    if (warn_no_basis) {
      warn_sub_basis(paste0(
        "The reference model fit does not give the bases of the smooth terms ",
        "for `nm_scheme = \"", nm_scheme, "\"`."
      ))
    }
    return(res)
  }
  data <- refmodel$fetch_data()
  if (!all(vapply(targets, function(tgt) {
    nrow(tgt$B) == nrow(data)
  }, logical(1)))) {
    warn_sub_basis(paste(
      "The submodel fits or the reference model fit do not have the",
      "observations of the reference model data."
    ))
    return(res)
  }
  # The data of some reference model fits (for example rstanarm::stan_gamm4()
  # with argument `random`) is a model frame; predict.gam() would then require
  # the response of the submodel fit in it:
  attr(data, "terms") <- NULL
  info <- if (is_fixed) {
    smooth_info_fixed(fits, data)
  } else {
    smooth_info_gam(fits, data)
  }
  if (is.character(info)) {
    warn_sub_basis(info)
    return(res)
  }
  coefs <- do.call(cbind, lapply(fits, stats::coef))
  icpt_nm <- mknms_icpt("(Intercept)", nm_scheme = nm_scheme)
  res_coef_nms <- colnames(res)
  if (nm_scheme == "brms") {
    icpt_nm <- paste0("b_", icpt_nm)
    res_coef_nms <- sub("^b_", "", res_coef_nms)
  }
  # The new columns of each mapped smooth term, by the name of its first column
  # in `res`:
  new_cols <- list()
  drop_nms <- character()
  for (j in seq_len(n_sm)) {
    lab <- info$labels[j]
    tgt <- targets[[smooth_key(list(label = lab), nm_scheme)]]
    idxs <- info$idxs[[j]]
    res_nms <- colnames(res)[match(names(stats::coef(fits[[1]]))[idxs],
                                   res_coef_nms)]
    mapped <- NULL
    if (!is.null(tgt) && !anyNA(res_nms) && icpt_nm %in% colnames(res)) {
      mapped <- smooth_map(
        lp_j = info$lp_mat[, idxs, drop = FALSE] %*%
          coefs[idxs, , drop = FALSE],
        tgt = tgt, sd_fun = info$sd_fun(j)
      )
    }
    if (is.null(mapped)) {
      warning("The smooth term `", lab, "` of the submodel does not ",
              "match a smooth term of the reference model fit. Its columns ",
              "are the coefficients in the basis of ", basis_txt, ".",
              call. = FALSE)
      next
    }
    if (!is.null(mapped$sd_problem)) {
      warning("The smooth term `", lab, "` of the submodel ",
              mapped$sd_problem, call. = FALSE)
    }
    res[, icpt_nm] <- res[, icpt_nm] + mapped$icpt
    new_cols[[res_nms[1]]] <- mapped$cols
    drop_nms <- c(drop_nms, res_nms)
  }
  if (!length(new_cols)) {
    return(res)
  }
  out <- lapply(colnames(res), function(nm) {
    if (nm %in% names(new_cols)) {
      return(new_cols[[nm]])
    }
    if (nm %in% drop_nms) {
      return(NULL)
    }
    return(res[, nm, drop = FALSE])
  })
  out <- do.call(cbind, out)
  rownames(out) <- rownames(res)
  return(out)
}

# For smooth_to_ref_basis(): the labels of the smooth terms of the `gam` fits
# `fits`, the positions `idxs` of their coefficients, the model matrix
# `lp_mat` of the fits for the reference model data `data`, and `sd_fun(j)`,
# which gives the function of smooth_map() for the SD columns of term `j`.
# Returns the reason (a string) if this is not possible.
smooth_info_gam <- function(fits, data) {
  fit_1 <- fits[[1]]
  if (!all(vapply(fits, function(fit) {
    NROW(fit$model) == nrow(data)
  }, logical(1)))) {
    return(paste(
      "The submodel fits or the reference model fit do not have the",
      "observations of the reference model data."
    ))
  }
  if (!all(vapply(fits, gam_same_smooths, logical(1), fit_ref = fit_1))) {
    return("The submodel fits of the projected draws differ.")
  }
  setup <- gam_setup_for_basis(fit_1, data)
  lp_mat <- tryCatch(
    stats::predict(fit_1, newdata = data, type = "lpmatrix"),
    error = function(e) NULL
  )
  if (is.null(setup) || is.null(lp_mat)) {
    return("The setup of the submodel fit could not be rebuilt.")
  }
  list(
    labels = vapply(fit_1$smooth, `[[`, character(1), "label"),
    idxs = lapply(fit_1$smooth, function(sm) sm$first.para:sm$last.para),
    lp_mat = lp_mat,
    sd_fun = function(j) {
      function(cols, qr_B1, tgt, tol) {
        smooth_sds(setup, j = j, fits = fits, qr_B1 = qr_B1, tgt = tgt,
                   tol = tol)
      }
    }
  )
}

# As smooth_info_gam(), for the fits on the fixed basis of divmin_smooth().
# The SD of a block of the target basis is the root mean square of the
# coefficients of the block in each draw (see smooth_sds_coef()).
smooth_info_fixed <- function(fits, data) {
  des <- fits[[1]]$design
  if (!all(vapply(fits, function(fit) identical(fit$design, des),
                  logical(1)))) {
    return("The submodel fits of the projected draws differ.")
  }
  lp_mat <- tryCatch(smooth_design_x(des, data), error = function(e) NULL)
  if (is.null(lp_mat) || nrow(lp_mat) != nrow(data)) {
    return("The basis of the submodel fit could not be rebuilt.")
  }
  list(
    labels = vapply(des$smooths, `[[`, character(1), "label"),
    idxs = des$idxs,
    lp_mat = lp_mat,
    sd_fun = function(j) smooth_sds_coef
  )
}

# The SD columns of a smooth term from its coefficients `cols` in the target
# basis `tgt` (one row per draw): for each block with an SD parameter, the
# root mean square of the coefficients of the block. In the target bases, the
# coefficients of a block have the prior N(0, SD^2 I), so this is the SD that
# the coefficients of the draw imply.
smooth_sds_coef <- function(cols, qr_B1, tgt, tol) {
  blks <- sort(unique(tgt$blk[tgt$blk > 0L]))
  if (!length(blks)) {
    return(list(sds = NULL, problem = NULL))
  }
  sds <- vapply(blks, function(b) {
    sqrt(rowMeans(cols[, tgt$blk == b, drop = FALSE]^2))
  }, numeric(nrow(cols)))
  sds <- matrix(sds, nrow = nrow(cols))
  colnames(sds) <- tgt$sd_nms[blks]
  return(list(sds = sds, problem = NULL))
}

# Whether the `gam` fit `fit` has the same smooth terms and coefficients as the
# `gam` fit `fit_ref`.
gam_same_smooths <- function(fit, fit_ref) {
  sm_info <- function(f) {
    lapply(f$smooth, function(sm) {
      list(sm$label, sm$first.para, sm$last.para, sm$first.sp, sm$last.sp)
    })
  }
  identical(sm_info(fit), sm_info(fit_ref)) &&
    identical(names(stats::coef(fit)), names(stats::coef(fit_ref)))
}

# The setup of mgcv::gam() (`fit = FALSE`) for the formula of the `gam` fit
# `fit` and the reference model data `data`, or `NULL`. The response does not
# matter for the basis and the penalties, so it is a constant.
gam_setup_for_basis <- function(fit, data) {
  fml <- fit$formula
  if (length(fml) != 3) {
    return(NULL)
  }
  resp_nm <- ".projpred_smooth_basis_y"
  fml[[2]] <- as.name(resp_nm)
  data[[resp_nm]] <- 0
  setup <- tryCatch(mgcv::gam(fml, data = data, fit = FALSE),
                    error = function(e) NULL)
  if (is.null(setup) || nrow(setup$X) != nrow(data) ||
      length(setup$smooth) != length(fit$smooth)) {
    return(NULL)
  }
  return(setup)
}

# Map a smooth term into the target basis `tgt` (an element of the output of
# smooth_targets()). `lp_j` is the linear predictor of the term (one column
# per fit). `sd_fun(cols, qr_B1, tgt, tol)` gives the SD columns (see
# smooth_sds() and smooth_sds_coef()).
# Returns `NULL` if the bases do not match, else a list with the intercept
# shifts `icpt` (one per fit), the new columns `cols` (one row per fit) and
# `sd_problem` (`NULL` or the end of a warning message about the SD columns).
smooth_map <- function(lp_j, tgt, sd_fun, tol = 1e-8) {
  B1 <- cbind(1, tgt$B)
  qr_B1 <- qr(B1)
  if (qr_B1$rank < ncol(B1)) {
    # A basis that contains the constant (a factor smooth, `bs = "fs"`, has
    # an effect for each level): no intercept shift.
    qr_B1 <- qr(tgt$B)
    if (qr_B1$rank < ncol(tgt$B) ||
        max(abs(qr.resid(qr_B1, rep(1, nrow(tgt$B))))) > tol) {
      return(NULL)
    }
    attr(qr_B1, "projpred_icpt") <- FALSE
  }
  if (max(abs(qr.resid(qr_B1, lp_j))) > tol * max(abs(lp_j), 1)) {
    return(NULL)
  }
  theta <- qr.coef(qr_B1, lp_j)
  has_icpt <- !isFALSE(attr(qr_B1, "projpred_icpt"))
  if (!has_icpt) {
    theta <- rbind(0, theta)
  }
  cols <- t(theta[-1, , drop = FALSE])
  colnames(cols) <- tgt$coef_nms
  sd_out <- sd_fun(cols = cols, qr_B1 = qr_B1, tgt = tgt, tol = tol)
  if (!is.null(sd_out$sds)) {
    # Within the term, the SD columns come after the columns without an SD
    # (brms: `bs_*`) and before the other coefficients:
    n0 <- sum(tgt$blk == 0L)
    cols <- cbind(cols[, seq_len(n0), drop = FALSE], sd_out$sds,
                  cols[, n0 + seq_len(ncol(cols) - n0), drop = FALSE])
  }
  return(list(icpt = theta[1, ], cols = cols, sd_problem = sd_out$problem))
}

# The SD columns of smooth term `j`: a list with `sds` (one row per fit in
# `fits`, or `NULL`) and `problem` (`NULL` or the end of a warning message).
smooth_sds <- function(setup, j, fits, qr_B1, tgt, tol) {
  no_sds <- function(problem) list(sds = NULL, problem = problem)
  sm <- setup$smooth[[j]]
  idxs <- sm$first.para:sm$last.para
  X_j <- setup$X[, idxs, drop = FALSE]
  pen_problem <- paste(
    "has penalties that do not match the SD parameters of the reference",
    "model fit. Its SD columns are missing."
  )
  if (max(abs(qr.resid(qr_B1, X_j))) > tol * max(abs(X_j), 1)) {
    return(no_sds(pen_problem))
  }
  if (length(idxs) != ncol(tgt$B)) {
    return(no_sds(paste(
      "has fewer basis functions than in the reference model fit (for",
      "example because of an identifiability constraint of mgcv::gam() for a",
      "term that overlaps another one). Its SD columns are missing."
    )))
  }
  T_j <- qr.coef(qr_B1, X_j)
  if (!isFALSE(attr(qr_B1, "projpred_icpt"))) {
    T_j <- T_j[-1, , drop = FALSE]
  }
  T_inv <- tryCatch(solve(T_j), error = function(e) NULL)
  if (is.null(T_inv) || is.null(sm$first.sp) || is.null(sm$last.sp) ||
      sm$last.sp < sm$first.sp) {
    return(no_sds(pen_problem))
  }
  sp_idxs <- sm$first.sp:sm$last.sp
  S_list <- setup$S[sp_idxs]
  if (!length(S_list) || anyNA(setup$off[sp_idxs])) {
    return(no_sds(pen_problem))
  }
  blk <- tgt$blk
  nblk <- length(tgt$sd_nms)
  # c_bk: the factor of penalty k on block b; pen_bk: whether penalty k acts on
  # block b (relative to the largest entry of the penalty); has_pen: whether
  # block b has a penalty.
  c_bk <- matrix(0, nblk, length(S_list))
  pen_bk <- matrix(FALSE, nblk, length(S_list))
  has_pen <- rep(FALSE, nblk)
  same_blk <- outer(blk, blk, "==") & outer(blk > 0L, blk > 0L, "&")
  for (k in seq_along(S_list)) {
    S_k <- matrix(0, length(idxs), length(idxs))
    off_k <- setup$off[sp_idxs[k]] - sm$first.para
    S_idxs <- off_k + seq_len(nrow(S_list[[k]]))
    if (off_k < 0 || max(S_idxs) > length(idxs)) {
      return(no_sds(pen_problem))
    }
    S_k[S_idxs, S_idxs] <- S_list[[k]]
    P_k <- crossprod(T_inv, S_k %*% T_inv)
    P_max <- max(abs(P_k))
    if (P_max == 0) {
      next
    }
    if (max(abs(P_k[!same_blk])) > tol * P_max) {
      return(no_sds(pen_problem))
    }
    for (b in seq_len(nblk)) {
      bi <- which(blk == b)
      c_b <- mean(diag(P_k)[bi])
      if (max(abs(P_k[bi, bi] - c_b * diag(length(bi)))) > tol * P_max) {
        return(no_sds(pen_problem))
      }
      c_bk[b, k] <- c_b
      pen_bk[b, k] <- abs(c_b) > tol * P_max
      has_pen[b] <- has_pen[b] || pen_bk[b, k]
    }
  }
  if (!any(has_pen)) {
    return(no_sds(pen_problem))
  }
  # The penalty of a block is negligible if kappa_b is below `tol_ident` times
  # the mean diagonal element of B_b' W B_b (W: the working weights of the
  # fit). Then the SD is not identified. A scale of 0 gives no SD either. (In
  # the `gam` part of a gamm4 fit, `sp` and `sig2` have the scale of the lme4
  # fit as a common factor; the SD does not depend on it, but this threshold
  # does. With a non-Gaussian family, the scale can differ from 1, so the
  # threshold moves by that factor.)
  tol_ident <- 1e-6
  B <- tgt$B
  info_fun <- function(w) {
    vapply(seq_len(nblk), function(b) {
      mean(colSums(B[, blk == b, drop = FALSE]^2 * w))
    }, numeric(1))
  }
  info_const <- info_fun(1)
  sp_list <- lapply(fits, function(fit) {
    if (!is.null(fit$full.sp)) fit$full.sp else fit$sp
  })
  # Only a guard: projpred does not accept arguments of s() and t2() (such as
  # `id` or `sp`) that would give other smoothing parameters.
  if (any(lengths(sp_list) != length(setup$S))) {
    return(no_sds(pen_problem))
  }
  sds <- do.call(rbind, Map(function(fit, sp) {
    kappa_b <- drop(c_bk %*% sp[sp_idxs])
    w <- fit$weights
    info_b <- if (length(w) == nrow(B) && any(w != 1)) {
      info_fun(w)
    } else {
      info_const
    }
    # Only for the blocks with a penalty and an identified SD. For a block
    # without a penalty, kappa_b is 0 up to rounding and can be negative:
    ident <- which(has_pen & kappa_b > tol_ident * info_b & fit$sig2 > 0)
    sd_b <- rep(NA_real_, nblk)
    sd_b[ident] <- sqrt(fit$sig2 / kappa_b[ident])
    # A block with a smoothing parameter at the value that stands for a
    # variance component of 0 (attribute `projpred_sp_zero`, see
    # as.matrix.projection()) has an SD of 0. One such penalty on a block is
    # sufficient: the precision of the block is then infinite. The comparison
    # is exact, so that a small positive variance component keeps its SD.
    sp_zero <- attr(fit, "projpred_sp_zero")
    if (!is.null(sp_zero)) {
      at_zero <- drop(pen_bk %*% (sp[sp_idxs] == sp_zero)) > 0
      sd_b[at_zero & !is.na(sd_b)] <- 0
    }
    sd_b
  }, fits, sp_list))
  sds <- sds[, has_pen, drop = FALSE]
  colnames(sds) <- tgt$sd_nms[has_pen]
  problem <- NULL
  if (anyNA(sds)) {
    n_na <- sum(rowSums(is.na(sds)) > 0)
    problem <- paste0(
      "has SD values that are not identified in ", n_na, " of ",
      length(fits), " projected draws, because the submodel fit does not ",
      "penalize the term (for example if the submodel reproduces the ",
      "reference model exactly). These SD values are `NA`."
    )
  }
  return(list(sds = sds, problem = problem))
}
