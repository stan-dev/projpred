# The arguments `k` and `bs` of s() and t2() terms in the submodel fitters and
# in the search. The reference models are custom reference models without
# Stan.

n_sa <- 120L
idx_sa <- seq_len(n_sa)
dat_sa <- data.frame(x = (sin(1.7 * idx_sa) + 1) / 2,
                     z = (cos(2.3 * idx_sa) + 1) / 2,
                     w = (sin(0.9 * idx_sa + 1) + 1) / 2,
                     v = cos(0.4 * idx_sa),
                     g = factor(paste0("g", idx_sa %% 6)))
eta_sa <- sin(2 * pi * dat_sa$x) + dat_sa$z * dat_sa$w + 0.5 * dat_sa$v
dat_sa$y <- eta_sa + 0.3 * sin(5.1 * idx_sa)
ndr_sa <- 5L
eta_draws_sa <- sapply(seq_len(ndr_sa), function(s) {
  eta_sa + 0.05 * sin(s * idx_sa + s)
})
# With group effects (for the GAMM submodels):
eff_g_sa <- c(-0.6, -0.3, 0, 0.2, 0.4, 0.5)
eta_draws_g_sa <- eta_draws_sa + eff_g_sa[as.integer(dat_sa$g)]
dat_new_sa <- data.frame(x = c(0.1, 0.5, 0.9, 0.3), z = c(0.2, 0.4, 0.6, 0.8),
                         w = c(0.7, 0.1, 0.5, 0.3), v = c(-0.5, 0, 0.5, 1),
                         g = factor(c("g0", "g1", "g2", "g5"),
                                    levels = levels(dat_sa$g)),
                         y = 0)

refm_sa <- function(fml, eta_draws = eta_draws_sa) {
  withCallingHandlers(init_refmodel(
    structure(list(), class = "custom_fit_sa"), data = dat_sa, formula = fml,
    family = gaussian(),
    ref_predfun = function(fit, newdata = NULL) {
      if (!is.null(newdata)) stop("Unexpected `newdata`.")
      eta_draws
    },
    extract_model_data = function(object, newdata, wrhs = NULL, orhs = NULL,
                                  extract_y = TRUE) {
      list(y = newdata$y, weights = rep(1, nrow(newdata)),
           offset = rep(0, nrow(newdata)))
    },
    dis = rep(0.3, ncol(eta_draws))
  ), warning = function(w) {
    if (grepl("cvrefbuilder|experimental", conditionMessage(w))) {
      invokeRestart("muffleWarning")
    }
  })
}

# The classes of the bases of mgcv:
bs_class_sa <- c(tp = "tprs.smooth", cr = "cr.smooth", ps = "pspline.smooth")

# The linear predictors of the projection `prj` for `dat_new_sa` (one row per
# projected draw):
lp_new_sa <- function(prj) {
  lp <- proj_linpred(prj, newdata = dat_new_sa, transform = FALSE,
                     integrated = FALSE)$pred
  matrix(lp, nrow(lp))
}

trms_gam_sa <- c("s(x, k = 4)", "s(z, bs = \"cr\", k = 6)",
                 "t2(w, v, bs = c(\"cr\", \"ps\"), k = c(3, 4))")
fml_gam_sa <- as.formula(paste("y ~", paste(trms_gam_sa, collapse = " + ")))

test_that(paste(
  "project() gives mgcv::gam() fits with the basis dimension and the basis",
  "type from `k` and `bs`"
), {
  skip_on_cran()
  # The mgcv::gam() fits, not the fits on the fixed basis:
  opts_old <- options(projpred.smooth_fixed_basis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  refm <- refm_sa(fml_gam_sa)
  prj <- project(refm, predictor_terms = trms_gam_sa, ndraws = ndr_sa,
                 verbose = FALSE)
  expect_length(prj$outdmin, ndr_sa)
  for (s in seq_len(ndr_sa)) {
    fit_s <- prj$outdmin[[s]]
    info <- paste("draw", s)
    expect_s3_class(fit_s, "gam")
    sm <- fit_s$smooth
    expect_identical(vapply(sm, "[[", character(1), "label"),
                     c("s(x)", "s(z)", "t2(w,v)"), info = info)
    expect_s3_class(sm[[1]], bs_class_sa[["tp"]])
    expect_s3_class(sm[[2]], bs_class_sa[["cr"]])
    expect_equal(c(sm[[1]]$bs.dim, sm[[2]]$bs.dim), c(4, 6), info = info)
    expect_identical(
      vapply(sm[[3]]$margin, function(mrg) class(mrg)[1], character(1)),
      unname(bs_class_sa[c("cr", "ps")]), info = info
    )
    expect_equal(vapply(sm[[3]]$margin, "[[", numeric(1), "bs.dim"), c(3, 4),
                 info = info)
    # The sum-to-zero constraint of mgcv removes one coefficient per term:
    expect_equal(vapply(sm, function(sm_j) {
      sm_j$last.para - sm_j$first.para + 1
    }, numeric(1)), c(3, 5, 11), info = info)
    # The same fit as from mgcv::gam() for the response of the draw:
    dat_s <- dat_sa
    dat_s$y_s <- as.vector(fit_s$y)
    fit_ref <- mgcv::gam(update(fml_gam_sa, y_s ~ .), data = dat_s)
    expect_equal(unname(coef(fit_s)), unname(coef(fit_ref)), tolerance = 1e-6,
                 info = info)
    expect_identical(names(coef(fit_s)), names(coef(fit_ref)), info = info)
  }
  # The responses of the draws are the reference model draws:
  expect_equal(
    sort(vapply(prj$outdmin, function(fit_s) sum(fit_s$y), numeric(1))),
    sort(colSums(eta_draws_sa)), tolerance = 1e-10
  )

  # Predictions for new data:
  lp_ref <- t(vapply(prj$outdmin, function(fit_s) {
    as.vector(predict(fit_s, newdata = dat_new_sa))
  }, numeric(nrow(dat_new_sa))))
  expect_equal(lp_new_sa(prj), lp_ref, tolerance = 1e-10)
})

test_that(paste(
  "the shared setup of mgcv::gam() for all draws takes smooth terms with `k`",
  "and `bs`"
), {
  refm <- refm_sa(fml_gam_sa)
  coefs_of <- function(prj) do.call(cbind, lapply(prj$outdmin, coef))
  # (The mgcv::gam() fits, not the fits on the fixed basis.)
  opts_old <- options(projpred.gam_shared = TRUE,
                      projpred.smooth_fixed_basis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  # The shared fits must not fall back to draw-wise fits:
  prj_shared <- with_mocked_bindings(
    project(refm, predictor_terms = trms_gam_sa, ndraws = ndr_sa,
            verbose = FALSE),
    fit_gam_callback = function(...) stop("draw-wise fallback")
  )
  # Draw-wise fits (gam_shared_callback() then returns `NULL`):
  options(projpred.gam_shared = FALSE)
  prj_drawwise <- project(refm, predictor_terms = trms_gam_sa, ndraws = ndr_sa,
                          verbose = FALSE)
  expect_identical(dim(coefs_of(prj_shared)), c(20L, ndr_sa))
  expect_equal(coefs_of(prj_shared), coefs_of(prj_drawwise), tolerance = 1e-8)
})

test_that("GAMM submodels take smooth terms with `k` and `bs`", {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  trms <- c("s(x, k = 4)", "s(z, bs = \"cr\", k = 5)", "(1 | g)")
  refm <- refm_sa(y ~ s(x, k = 4) + s(z, bs = "cr", k = 5) + (1 | g),
                  eta_draws = eta_draws_g_sa)
  # The known warnings of the multilevel projections and of lme4:
  prj_of <- function(fixed, ndraws) {
    opts_old <- options(projpred.mlvl_fixed_basis = fixed)
    on.exit(options(opts_old))
    withCallingHandlers(
      project(refm, predictor_terms = trms, ndraws = ndraws, verbose = FALSE),
      warning = function(w) {
        if (grepl(paste("issue #323|can be near zero|might not have converged",
                        "failed to converge", sep = "|"),
                  conditionMessage(w))) {
          invokeRestart("muffleWarning")
        }
      }
    )
  }

  # The fits on the fixed basis:
  fit_fx <- prj_of(TRUE, ndraws = 2)$outdmin[[1]]
  expect_s3_class(fit_fx, "projpred_gamm_fixed")
  sm_fx <- fit_fx$design$smooths
  expect_identical(vapply(sm_fx, "[[", character(1), "label"),
                   c("s(x)", "s(z)"))
  expect_s3_class(sm_fx[[1]], bs_class_sa[["tp"]])
  expect_s3_class(sm_fx[[2]], bs_class_sa[["cr"]])
  # The basis columns: `k` minus the sum-to-zero constraint:
  expect_equal(unname(lengths(fit_fx$design$idxs)), c(3, 4))

  # The fits of gamm4::gamm4():
  prj <- prj_of(FALSE, ndraws = ndr_sa)
  for (s in seq_len(ndr_sa)) {
    fit_s <- prj$outdmin[[s]]
    info <- paste("draw", s)
    expect_s3_class(fit_s, "gamm4")
    sm <- fit_s$gam$smooth
    expect_identical(vapply(sm, "[[", character(1), "label"),
                     c("s(x)", "s(z)"), info = info)
    expect_s3_class(sm[[1]], bs_class_sa[["tp"]])
    expect_s3_class(sm[[2]], bs_class_sa[["cr"]])
    expect_equal(c(sm[[1]]$bs.dim, sm[[2]]$bs.dim), c(4, 5), info = info)
    expect_equal(vapply(sm, function(sm_j) {
      sm_j$last.para - sm_j$first.para + 1
    }, numeric(1)), c(3, 4), info = info)
  }
  # Predictions for new data (with the group levels of the fit): the `gam`
  # part and the group-level intercepts.
  lp_ref <- t(vapply(prj$outdmin, function(fit_s) {
    as.vector(predict(fit_s$gam, newdata = dat_new_sa)) +
      lme4::ranef(fit_s$mer)$g[as.character(dat_new_sa$g), 1]
  }, numeric(nrow(dat_new_sa))))
  expect_equal(lp_new_sa(prj), lp_ref, tolerance = 1e-10)
})

test_that(paste(
  "the forward search ranks a smooth term with `k` or `bs` after the linear",
  "term of its predictor, and project() drops that linear term"
), {
  s_x <- "s(x, k = 4)"
  s_z <- "s(z, bs = \"cr\")"
  refm <- refm_sa(y ~ s(x, k = 4) + s(z, bs = "cr") + v)
  vs <- varsel(refm, method = "forward", nclusters = 1,
               ndraws_pred = ndr_sa, verbose = FALSE)
  rk <- ranking(vs)$fulldata
  expect_setequal(rk, c("x", "z", "v", s_x, s_z))
  expect_lt(match("x", rk), match(s_x, rk))
  expect_lt(match("z", rk), match(s_z, rk))

  # Search terms with another spacing give the term labels:
  vs_st <- varsel(refm, method = "forward", nclusters = 1,
                  ndraws_pred = ndr_sa, verbose = FALSE,
                  search_terms = c("x", "v", "s(x,k=4)"))
  rk_st <- ranking(vs_st)$fulldata
  expect_setequal(rk_st, c("x", "v", s_x))
  expect_lt(match("x", rk_st), match(s_x, rk_st))

  opts_old <- options(projpred.mssg_smooth_linear = TRUE)
  on.exit(options(opts_old), add = TRUE)
  expect_message(
    prj <- project(refm, predictor_terms = c("x", s_x, "v"), ndraws = ndr_sa,
                   verbose = FALSE),
    paste("drops the linear term(s) `x` from a submodel that also has the",
          "smooth term(s) `s(x, k = 4)`"),
    fixed = TRUE
  )
  expect_identical(names(coef(prj$outdmin[[1]])),
                   c("(Intercept)", "v", paste0("s(x).", 1:3)))
})

test_that(paste(
  "cv_varsel() with LOO CV and validated search works with a smooth term",
  "with `k`"
), {
  skip_on_cran()
  s_x <- "s(x, k = 4)"
  # More draws, for the importance sampling of LOO CV:
  eta_draws <- sapply(seq_len(40), function(s) {
    eta_sa + 0.05 * sin(s * idx_sa + s)
  })
  refm <- refm_sa(y ~ s(x, k = 4) + v, eta_draws = eta_draws)
  opts_old <- options(projpred.warn_psis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  # (The seed fixes the clusters of the performance evaluation.) Without the
  # PSIS diagnostics, the importance sampling of the fast PSIS-LOO CV along the
  # full-data search path gives no warning:
  expect_no_warning(
    cvvs <- cv_varsel(refm, cv_method = "LOO", validate_search = TRUE,
                      method = "forward", nclusters = 1, nclusters_pred = 2,
                      seed = 4827, verbose = FALSE)
  )
  rk <- ranking(cvvs)
  expect_setequal(rk$fulldata, c("x", "v", s_x))
  expect_identical(dim(rk$foldwise), c(n_sa, 3L))
  # In each fold, the smooth term comes after the linear term:
  expect_true(all(apply(rk$foldwise, 1, function(rk_i) {
    match("x", rk_i) < match(s_x, rk_i)
  })))
  smmry <- summary(cvvs, stats = "mlpd")$perf_sub
  expect_identical(nrow(smmry), 4L)
  expect_false(anyNA(smmry$mlpd))
})
