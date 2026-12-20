# varsel() ----------------------------------------------------------------

test_that(paste(
  "`object` of class `refmodel` and arguments `method`, `nterms_max`,",
  "`nclusters`, and `nclusters_pred` work"
), {
  skip_if_not(run_vs)
  for (tstsetup in kept_tst("vs", names(args_vs))) {
    tstsetup_ref <- args_vs[[tstsetup]]$tstsetup_ref
    mod_crr <- args_vs[[tstsetup]]$mod_nm
    fam_crr <- args_vs[[tstsetup]]$fam_nm
    prj_crr <- args_vs[[tstsetup]]$prj_nm
    meth_exp_crr <- args_vs[[tstsetup]]$method %||% "forward"
    vsel_tester(
      get_vs(tstsetup),
      refmod_expected = get_ref(tstsetup_ref),
      prd_trms_len_expected = args_vs[[tstsetup]]$nterms_max,
      method_expected = meth_exp_crr,
      search_terms_expected = args_vs[[tstsetup]]$search_terms,
      search_trms_empty_size =
        length(args_vs[[tstsetup]]$search_terms) &&
        all(grepl("\\+", args_vs[[tstsetup]]$search_terms)),
      search_control_expected = args_vs[[tstsetup]][c("avoid.increase")],
      info_str = tstsetup
    )
  }
})

test_that("invalid `object` fails", {
  expect_error(varsel(rnorm(5), verbose = FALSE),
               "no applicable method")
})

test_that("invalid `method` fails", {
  skip_if_no_setups(args_ref)
  for (tstsetup in kept_tst("ref", names(args_ref))) {
    expect_error(varsel(get_ref(tstsetup), method = "k-fold"),
                 paste0("^`method` must be one of \"forward\" or \"L1\", ",
                        "not \"k-fold\"\\."),
                 info = tstsetup)
    if (args_ref[[tstsetup]]$mod_nm != "glm") {
      expect_error(varsel(get_ref(tstsetup), method = "L1"),
                   paste("^L1 search is only supported for reference models",
                         "without multilevel and without additive",
                         "\\(\"smoothing\"\\) terms\\.$"),
                   info = tstsetup)
    }
    if (args_ref[[tstsetup]]$mod_nm == "glm" &&
        args_ref[[tstsetup]]$prj_nm == "augdat") {
      expect_error(varsel(get_ref(tstsetup), method = "L1"),
                   paste("^Currently, the augmented-data projection may not be",
                         "combined with an L1 search\\.$"),
                   info = tstsetup)
    }
  }
})

test_that("the projection cache does not change the results", {
  skip_if_not(run_vs)
  # GLMs (traditional projection) of the families covered by the multi-draw
  # fitters:
  is_glm_multi <- function(args_i) {
    identical(args_i$mod_nm, "glm") && identical(args_i$prj_nm, "trad") &&
      args_i$fam_nm %in% c("gauss", "brnll", "binom", "poiss")
  }
  tstsetups <- names(args_vs)[vapply(args_vs, is_glm_multi, logical(1))]
  expect_gt(length(tstsetups), 0)
  for (tstsetup in kept_tst("vs", tstsetups)) {
    args_vs_i <- args_vs[[tstsetup]]
    vs_nocache <- withr::with_options(
      list(projpred.proj_cache = FALSE),
      do.call(varsel, c(
        list(object = get_ref(args_vs_i$tstsetup_ref)),
        excl_nonargs(args_vs_i)
      ))
    )
    expect_equal(vs_nocache, get_vs(tstsetup), info = tstsetup)
  }
  expect_identical(proj_cache$depth, 0L)
  expect_length(proj_cache$stores, 0)

  # cv_varsel() with LOO CV and a validated search (the folds reuse the cache
  # entries of the full-data search):
  skip_if_not(run_cvvs)
  # (The setup uses L1 search for these models, so the forward search is set
  # here.)
  is_cv_case <- function(args_i) {
    is_glm_multi(args_i) && args_i$fam_nm != "gauss" &&
      !identical(args_i$cv_method, "kfold")
  }
  tstsetups_cv <- names(args_cvvs)[vapply(args_cvvs, is_cv_case,
                                          logical(1))]
  expect_gt(length(tstsetups_cv), 0)
  for (tstsetup in kept_tst("cvvs", tstsetups_cv, 2)) {
    args_cvvs_i <- args_cvvs[[tstsetup]]
    args_cvvs_i$method <- "forward"
    args_cvvs_i$validate_search <- TRUE
    args_cvvs_i$nloo <- 5L
    cvvs_call <- function() {
      suppressWarnings(do.call(cv_varsel, c(
        list(object = get_ref(args_cvvs_i$tstsetup_ref)),
        excl_nonargs(args_cvvs_i)
      )))
    }
    cvvs_cache <- cvvs_call()
    cvvs_nocache <- withr::with_options(list(projpred.proj_cache = FALSE),
                                        cvvs_call())
    expect_equal(cvvs_nocache, cvvs_cache, info = tstsetup)
    # Size limit 0: each new entry changes the generations of the cache, and
    # each hit in the `old` generation does so again:
    cvvs_small <- withr::with_options(list(projpred.proj_cache_mb = 0),
                                      cvvs_call())
    expect_equal(cvvs_small, cvvs_cache, info = tstsetup)
  }
  expect_identical(proj_cache$depth, 0L)
})

test_that("the projection cache keeps its size limit", {
  val <- numeric(100)
  val_bytes <- as.numeric(utils::object.size(val))
  # Room for one entry:
  opts_old <- options(projpred.proj_cache_mb = 1.5 * val_bytes / 2^20)
  on.exit(options(opts_old), add = TRUE)
  proj_cache_enter()
  on.exit(proj_cache_exit(), add = TRUE)
  store <- proj_cache_store(list(fetch_data = local(function() NULL)))
  store2 <- proj_cache_store(list(fetch_data = local(function() NULL)))
  expect_length(proj_cache$stores, 2)
  proj_cache_put(store2, "z", val)
  # Change of generations in both stores: `z` moves to `old`:
  proj_cache_put(store, "a", val)
  expect_true(exists("z", envir = store2$old, inherits = FALSE))
  expect_identical(proj_cache_get(store, "a"), val)
  # Change of generations: `a` moves to `old`, `z` is dropped:
  proj_cache_put(store, "b", val)
  expect_true(exists("a", envir = store$old, inherits = FALSE))
  expect_false(exists("a", envir = store$cur, inherits = FALSE))
  expect_null(proj_cache_get(store2, "z"))
  # A hit in `old` moves `a` back to `cur` (and `b` to `old`):
  expect_identical(proj_cache_get(store, "a"), val)
  expect_true(exists("a", envir = store$cur, inherits = FALSE))
  expect_true(exists("b", envir = store$old, inherits = FALSE))
  # The next change of generations drops `b`:
  proj_cache_put(store, "c", val)
  expect_null(proj_cache_get(store, "b"))
  expect_identical(proj_cache_get(store, "a"), val)
  expect_lte(proj_cache$bytes, 1.5 * val_bytes)
  # A key of more than 10000 bytes (too long for a name) is not cached:
  long_key <- strrep("x", 10001)
  bytes_old <- proj_cache$bytes
  proj_cache_put(store, long_key, val)
  expect_null(proj_cache_get(store, long_key))
  expect_identical(proj_cache$bytes, bytes_old)
  expect_identical(proj_cache_get(store, "a"), val)
  # A nested call keeps the cache and its limit:
  options(projpred.proj_cache_mb = 0)
  proj_cache_enter()
  proj_cache_exit()
  expect_identical(proj_cache_get(store, "a"), val)
  expect_identical(proj_cache$limit, 1.5 * val_bytes)
  expect_length(proj_cache$stores, 2)
  # The outermost exit empties the cache:
  proj_cache_exit()
  expect_identical(proj_cache$depth, 0L)
  expect_length(proj_cache$stores, 0)
  expect_identical(proj_cache$bytes, 0)
  # An invalid limit:
  options(projpred.proj_cache_mb = NA)
  expect_error(proj_cache_enter(), "projpred.proj_cache_mb")
  expect_identical(proj_cache$depth, 0L)
  # (proj_cache_exit() of the on.exit() call above keeps `depth` at 0.)
})

test_that("`seed` works (and restores the RNG state afterwards)", {
  skip_if_not(run_vs)
  # To save time:
  tstsetups <- grep("\\.glm\\.gauss\\.", names(args_vs), value = TRUE)
  for (tstsetup in kept_tst("vs", tstsetups)) {
    args_vs_i <- args_vs[[tstsetup]]
    vs_orig <- get_vs(tstsetup)
    rand_orig <- runif(1) # Just to advance `.Random.seed[2]`.
    .Random.seed_repr1 <- .Random.seed
    vs_repr <- do.call(varsel, c(
      list(object = get_ref(args_vs_i$tstsetup_ref)),
      excl_nonargs(args_vs_i)
    ))
    .Random.seed_repr2 <- .Random.seed
    rand_new <- runif(1) # Just to advance `.Random.seed[2]`.
    # Expected equality:
    expect_equal(vs_repr, vs_orig, info = tstsetup)
    expect_equal(.Random.seed_repr2, .Random.seed_repr1, info = tstsetup)
    # Expected inequality:
    expect_false(isTRUE(all.equal(rand_new, rand_orig)), info = tstsetup)
  }
})

## d_test -----------------------------------------------------------------

test_that(paste(
  "`d_test` set to the training data gives the same results as its default"
), {
  skip_if_not(run_vs)
  tstsetups <- names(args_vs)
  for (tstsetup in kept_tst("vs", tstsetups)) {
    args_vs_i <- args_vs[[tstsetup]]
    tstsetup_ref <- args_vs_i$tstsetup_ref
    pkg_crr <- args_vs_i$pkg_nm
    mod_crr <- args_vs_i$mod_nm
    fam_crr <- args_vs_i$fam_nm
    prj_crr <- args_vs_i$prj_nm
    if (!all(get_ref(tstsetup_ref)$offset == 0)) {
      offs_crr <- offs_tst
    } else {
      offs_crr <- rep(0, nobsv)
    }
    if (!all(get_ref(tstsetup_ref)$wobs == 1)) {
      wobs_crr <- wobs_tst
    } else {
      wobs_crr <- rep(1, nobsv)
    }
    formul_fit_crr <- args_fit[[args_vs_i$tstsetup_fit]]$formula
    dat_crr <- get_dat_formul(formul_crr = formul_fit_crr,
                              needs_adj = grepl("\\.spclformul", tstsetup))
    d_test_crr <- list(
      data = dat,
      offset = offs_crr,
      weights = wobs_crr,
      y = dat_crr[[stdize_lhs(formul_fit_crr)$y_nm]]
    )
    y_oscale_crr <- d_test_crr$y
    if (prj_crr %in% c("latent", "augdat")) {
      if (use_fac) {
        yunqs <- yunq_chr
      } else {
        yunqs <- as.character(yunq_num)
      }
      if (!(prj_crr == "latent" && fam_crr == "brnll")) {
        lvls_crr <- args_ref[[args_vs_i$tstsetup_ref]]$augdat_y_unqs
        lvls_crr <- lvls_crr %||%
          args_ref[[args_vs_i$tstsetup_ref]]$latent_y_unqs
        lvls_crr <- lvls_crr %||% yunqs
        y_oscale_crr <- factor(as.character(y_oscale_crr), levels = lvls_crr,
                               ordered = is.ordered(y_oscale_crr))
      }
      if (prj_crr == "augdat") {
        d_test_crr$y <- y_oscale_crr
      } else if (prj_crr == "latent") {
        d_test_crr$y <- colMeans(
          unname(posterior_linpred(get_fit(args_vs_i$tstsetup_fit)))
        )
      }
    }
    d_test_crr$y_oscale <- y_oscale_crr
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    vs_repr <- suppressWarnings(do.call(varsel, c(
      list(object = get_ref(tstsetup_ref), d_test = d_test_crr),
      excl_nonargs(args_vs_i)
    )))
    meth_exp_crr <- args_vs_i$method %||% "forward"
    vsel_tester(
      vs_repr,
      refmod_expected = get_ref(tstsetup_ref),
      ywtest_expected = setNames(
        as.data.frame(d_test_crr[nms_y_wobs_test(wobs_nm = "weights")]),
        nms_y_wobs_test()
      ),
      prd_trms_len_expected = args_vs_i$nterms_max,
      method_expected = meth_exp_crr,
      search_terms_expected = args_vs_i$search_terms,
      search_trms_empty_size =
        length(args_vs_i$search_terms) &&
        all(grepl("\\+", args_vs_i$search_terms)),
      search_control_expected = args_vs_i[c("avoid.increase")],
      info_str = tstsetup
    )
    expect_equal(
      drop_mer_ptrs(vs_repr[setdiff(names(vs_repr),
                                    c("type_test", "y_wobs_test"))]),
      drop_mer_ptrs(get_vs(tstsetup)[setdiff(names(get_vs(tstsetup)),
                                            c("type_test",
                                              "y_wobs_test"))]),
      info = tstsetup
    )
    y_wobs_test_orig <- get_vs(tstsetup)$y_wobs_test
    if (pkg_crr == "brms") {
      # brms seems to set argument `contrasts`, but this is not important for
      # projpred, so ignore it in the comparison:
      attr(y_wobs_test_orig$y, "contrasts") <- NULL
      attr(y_wobs_test_orig$y_oscale, "contrasts") <- NULL
    }
    expect_equal(vs_repr$y_wobs_test, y_wobs_test_orig, info = tstsetup)
  }
})

test_that(paste(
  "`d_test` set to actual test data gives a `<vsel_object>$summaries$sub`",
  "object that can be reproduced by proj_linpred() and a",
  "`<vsel_object>$summaries$ref` object that can be reproduced by",
  "posterior_epred() and log_lik()"
), {
  skip_if_not(run_vs)
  withr::local_preserve_seed()
  tstsetups <- names(args_vs)
  for (tstsetup in kept_tst("vs", tstsetups)) {
    args_vs_i <- args_vs[[tstsetup]]
    tstsetup_ref <- args_vs_i$tstsetup_ref
    pkg_crr <- args_vs_i$pkg_nm
    mod_crr <- args_vs_i$mod_nm
    fam_crr <- args_vs_i$fam_nm
    prj_crr <- args_vs_i$prj_nm
    if (!all(get_ref(tstsetup_ref)$offset == 0)) {
      offs_crr <- offs_indep
    } else {
      offs_crr <- rep(0, nobsv_indep)
    }
    if (!all(get_ref(tstsetup_ref)$wobs == 1)) {
      wobs_crr <- wobs_indep
    } else {
      wobs_crr <- rep(1, nobsv_indep)
    }
    formul_fit_crr <- args_fit[[args_vs_i$tstsetup_fit]]$formula
    y_nm_crr <- stdize_lhs(formul_fit_crr)$y_nm
    dat_indep_crr <- get_dat_formul(
      formul_crr = formul_fit_crr,
      needs_adj = grepl("\\.spclformul", tstsetup),
      dat_crr = dat_indep
    )
    d_test_crr <- list(
      data = dat_indep,
      offset = offs_crr,
      weights = wobs_crr,
      y = dat_indep_crr[[y_nm_crr]]
    )
    y_oscale_crr <- d_test_crr$y
    if (prj_crr %in% c("latent", "augdat")) {
      if (use_fac) {
        yunqs <- yunq_chr
      } else {
        yunqs <- as.character(yunq_num)
      }
      if (!(prj_crr == "latent" && fam_crr == "brnll")) {
        lvls_crr <- args_ref[[args_vs_i$tstsetup_ref]]$augdat_y_unqs
        lvls_crr <- lvls_crr %||%
          args_ref[[args_vs_i$tstsetup_ref]]$latent_y_unqs
        lvls_crr <- lvls_crr %||% yunqs
        y_oscale_crr <- factor(as.character(y_oscale_crr), levels = lvls_crr,
                               ordered = is.ordered(y_oscale_crr))
      }
      if (prj_crr == "augdat") {
        d_test_crr$y <- y_oscale_crr
      } else if (prj_crr == "latent") {
        if (pkg_crr == "rstanarm") {
          post_linpred <- posterior_linpred(get_fit(args_vs_i$tstsetup_fit),
                                            newdata = dat_indep,
                                            offset = d_test_crr$offset)
        } else {
          post_linpred <- posterior_linpred(get_fit(args_vs_i$tstsetup_fit),
                                            newdata = dat_indep)
        }
        d_test_crr$y <- colMeans(unname(post_linpred))
      }
    }
    d_test_crr$y_oscale <- y_oscale_crr
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    vs_indep <- suppressWarnings(do.call(varsel, c(
      list(object = get_ref(tstsetup_ref), d_test = d_test_crr),
      excl_nonargs(args_vs_i)
    )))
    meth_exp_crr <- args_vs_i$method %||% "forward"
    vsel_tester(
      vs_indep,
      refmod_expected = get_ref(tstsetup_ref),
      ywtest_expected = setNames(
        as.data.frame(d_test_crr[nms_y_wobs_test(wobs_nm = "weights")]),
        nms_y_wobs_test()
      ),
      prd_trms_len_expected = args_vs_i$nterms_max,
      method_expected = meth_exp_crr,
      search_terms_expected = args_vs_i$search_terms,
      search_trms_empty_size =
        length(args_vs_i$search_terms) &&
        all(grepl("\\+", args_vs_i$search_terms)),
      search_control_expected = args_vs_i[c("avoid.increase")],
      info_str = tstsetup
    )

    ### Summaries for the submodels -------------------------------------------

    if (!(getOption("projpred.mlvl_pred_new", FALSE) &&
          mod_crr %in% c("glmm", "gamm") &&
          any(grepl("\\|", vs_indep$predictor_ranking)))) {
      # In the negation of this case (i.e., multilevel models with option
      # `projpred.mlvl_pred_new` being set to `TRUE`), proj_linpred() can't be
      # used to calculate the reference model's performance statistics because
      # proj_linpred()'s argument `.seed` cannot be set such that the
      # .Random.seed from inside proj_linpred() at the place where the new
      # group-level effects are drawn coincides with .Random.seed from inside
      # varsel() at the place where the new group-level effects are drawn (not
      # even `.seed = NA` with an appropriate preparation is possible).

      # For getting the correct seed in proj_linpred():
      set.seed(args_vs_i$seed)
      p_sel_dummy <- get_refdist(get_ref(tstsetup_ref),
                                 nclusters = vs_indep$nprjdraws_search)
      # Use suppressWarnings() because test_that() somehow redirects stderr()
      # and so throws warnings that projpred wants to capture internally:
      pl_indep <- suppressWarnings(proj_linpred(
        vs_indep,
        newdata = dat_indep_crr,
        offsetnew = d_test_crr$offset,
        weightsnew = d_test_crr$weights,
        transform = TRUE,
        integrated = TRUE,
        .seed = NA,
        nterms = c(0L, seq_along(vs_indep$predictor_ranking)),
        nclusters = args_vs_i$nclusters_pred,
        seed = NA
      ))
      summ_sub_ch <- lapply(pl_indep, function(pl_indep_k) {
        names(pl_indep_k)[names(pl_indep_k) == "pred"] <- "mu"
        names(pl_indep_k)[names(pl_indep_k) == "lpd"] <- "lppd"
        pl_indep_k$mu <- unname(drop(pl_indep_k$mu))
        pl_indep_k$lppd <- drop(pl_indep_k$lppd)
        if (!is.null(get_ref(tstsetup_ref)$family$cats)) {
          pl_indep_k$mu <- structure(
            as.vector(pl_indep_k$mu),
            ndiscrete = length(get_ref(tstsetup_ref)$family$cats),
            class = "augvec"
          )
        }
        return(pl_indep_k)
      })
      if (prj_crr == "latent") {
        # For getting the correct seed in proj_linpred():
        set.seed(args_vs_i$seed)
        p_sel_dummy <- get_refdist(get_ref(tstsetup_ref),
                                   nclusters = vs_indep$nprjdraws_search)
        dat_indep_crr[[paste0(".", y_nm_crr)]] <- d_test_crr$y
        expect_warning_all(
          pl_indep_lat <- proj_linpred(
            vs_indep,
            newdata = dat_indep_crr,
            offsetnew = d_test_crr$offset,
            weightsnew = d_test_crr$weights,
            transform = FALSE,
            integrated = TRUE,
            .seed = NA,
            nterms = c(0L, seq_along(vs_indep$predictor_ranking)),
            nclusters = args_vs_i$nclusters_pred,
            seed = NA
          ),
          get_warn_wrhs_orhs(tstsetup, weightsnew = d_test_crr$weights,
                             offsetnew = d_test_crr$offset),
          info = tstsetup
        )
        y_lat_mat <- matrix(d_test_crr$y, nrow = args_vs_i$nclusters_pred,
                            ncol = nobsv_indep, byrow = TRUE)
        summ_sub_ch_lat <- lapply(seq_along(pl_indep_lat), function(k_idx) {
          pl_indep_k <- pl_indep_lat[[k_idx]]
          names(pl_indep_k)[names(pl_indep_k) == "pred"] <- "mu"
          names(pl_indep_k)[names(pl_indep_k) == "lpd"] <- "lppd"
          pl_indep_k$mu <- unname(drop(pl_indep_k$mu))
          pl_indep_k$lppd <- drop(pl_indep_k$lppd)
          return(pl_indep_k)
        })
        summ_sub_ch <- lapply(seq_along(summ_sub_ch), function(k_idx) {
          c(summ_sub_ch_lat[[k_idx]], list("oscale" = summ_sub_ch[[k_idx]]))
        })
      }
      names(summ_sub_ch) <- NULL
      expect_equal(vs_indep$summaries$sub, summ_sub_ch,
                   tolerance = .Machine$double.eps, info = tstsetup)
    }

    ### Summaries for the reference model -------------------------------------

    if (getOption("projpred.mlvl_pred_new", FALSE)) {
      dat_indep_crr$z.1 <- as.factor(paste0("NEW_", dat_indep_crr$z.1))
    }
    if (pkg_crr == "rstanarm") {
      mu_new <- rstantools::posterior_epred(get_ref(tstsetup_ref)$fit,
                                            newdata = dat_indep_crr,
                                            offset = d_test_crr$offset)
      if (fam_crr == "cumul") {
        eta_new <- rstantools::posterior_linpred(get_ref(tstsetup_ref)$fit,
                                                 newdata = dat_indep_crr,
                                                 offset = d_test_crr$offset)
        # The following shows that in case of an rstanarm::stan_polr() fit,
        # rstantools::posterior_epred() returns the linear predictors with a
        # threshold of zero, transformed to response scale (which is not really
        # helpful):
        mu_new_ch <- augdat_ilink_cumul(
          array(eta_new, dim = c(dim(eta_new), 1L)),
          link = link_str
        )
        stopifnot(isTRUE(all.equal(unname(mu_new), mu_new_ch[, , 1],
                                   tolerance = .Machine$double.eps)))
        # Therefore, `mu_new` has to be adapted to incorporate the correct
        # thresholds:
        drws <- as.matrix(get_ref(tstsetup_ref)$fit)
        drws_thres <- drws[, grep("\\|", colnames(drws))]
        mu_new <- apply(drws_thres, 2, function(thres_vec) {
          thres_vec - eta_new
        }, simplify = FALSE)
        mu_new <- abind::abind(mu_new, rev.along = 0)
        mu_new <- augdat_ilink_cumul(mu_new, link = link_str)
      }
      if (grepl("\\.without_wobs", tstsetup)) {
        lppd_new <- rstantools::log_lik(get_ref(tstsetup_ref)$fit,
                                        newdata = dat_indep_crr,
                                        offset = d_test_crr$offset)
      } else {
        # Currently, rstanarm issue #567 causes an error to be thrown when
        # calling log_lik(). Therefore, use the following dummy which guarantees
        # test success:
        lppd_new <- matrix(vs_indep$summaries$ref$lppd,
                           nrow = nrefdraws, ncol = nobsv_indep, byrow = TRUE)
      }
      if (prj_crr == "latent") {
        mu_new_lat <- rstantools::posterior_linpred(get_ref(tstsetup_ref)$fit,
                                                    newdata = dat_indep_crr,
                                                    offset = d_test_crr$offset)
      }
    } else if (pkg_crr == "brms") {
      expr_seed <- expression({
        set.seed(seed2_tst)
        kfold_seed_dummy <- sample.int(.Machine$integer.max, 1)
        refprd_seed_dummy <- sample.int(.Machine$integer.max, 1)
        set.seed(refprd_seed_dummy)
      })
      eval(expr_seed)
      mu_new <- rstantools::posterior_epred(get_ref(tstsetup_ref)$fit,
                                            newdata = dat_indep_crr,
                                            allow_new_levels = TRUE,
                                            sample_new_levels = "gaussian")
      if (fam_crr == "binom") {
        # Compared to rstanarm, brms uses a different convention for the
        # binomial family: The values returned by posterior_epred() are not
        # probabilities, but the expected values on the scale of the response
        # (so the probabilities multiplied by the number of trials). Thus, we
        # have to revert this here:
        mu_new <- mu_new / matrix(wobs_indep, nrow = nrow(mu_new),
                                  ncol = ncol(mu_new), byrow = TRUE)
      }
      eval(expr_seed)
      lppd_new <- rstantools::log_lik(get_ref(tstsetup_ref)$fit,
                                      newdata = dat_indep_crr,
                                      allow_new_levels = TRUE,
                                      sample_new_levels = "gaussian")
      if (prj_crr == "latent") {
        eval(expr_seed)
        mu_new_lat <- rstantools::posterior_linpred(
          get_ref(tstsetup_ref)$fit,
          newdata = dat_indep_crr,
          allow_new_levels = TRUE,
          sample_new_levels = "gaussian"
        )
      }
    }
    if (length(dim(mu_new)) == 2) {
      mu_new <- colMeans(mu_new)
    } else if (length(dim(mu_new)) == 3) {
      # In fact, we have `identical(colMeans(mu_new), apply(mu_new, c(2, 3),
      # mean))` giving `TRUE`, but it's better to be explicit:
      ncat_crr <- dim(mu_new)[3]
      mu_new <- apply(mu_new, c(2, 3), mean)
      mu_new <- structure(as.vector(mu_new), ndiscrete = ncat_crr,
                          class = "augvec")
    } else {
      stop("Unexpected number of margins for `mu_new`.")
    }
    summ_ref_ch <- list(
      mu = unname(mu_new),
      lppd = unname(apply(lppd_new, 2, log_sum_exp) - log(nrefdraws))
    )
    if (prj_crr == "augdat" && fam_crr %in% c("brnll", "binom")) {
      summ_ref_ch$mu <- structure(c(1 - summ_ref_ch$mu, summ_ref_ch$mu),
                                  ndiscrete = 2, class = "augvec")
    }
    if (prj_crr == "latent") {
      y_lat_mat <- matrix(d_test_crr$y, nrow = nrefdraws, ncol = nobsv_indep,
                          byrow = TRUE)
      lppd_new_lat <- dnorm(y_lat_mat, mean = mu_new_lat,
                            sd = get_ref(tstsetup_ref)$dis, log = TRUE)
      summ_ref_ch_lat <- list(
        mu = unname(colMeans(mu_new_lat)),
        lppd = unname(apply(lppd_new_lat, 2, log_sum_exp) - log(nrefdraws))
      )
      summ_ref_ch <- c(summ_ref_ch_lat, list("oscale" = summ_ref_ch))
    }
    expect_equal(vs_indep$summaries$ref, summ_ref_ch,
                 tolerance = 1e3 * .Machine$double.eps, info = tstsetup)
    lppd_ref_ch2 <- unname(loo::elpd(lppd_new)$pointwise[, "elpd"])
    if (prj_crr == "latent") {
      lppd_ref_ch2_oscale <- lppd_ref_ch2
      expect_equal(vs_indep$summaries$ref$oscale$lppd, lppd_ref_ch2_oscale,
                   tolerance = 1e2 * .Machine$double.eps, info = tstsetup)
      lppd_ref_ch2 <- loo::elpd(lppd_new_lat)$pointwise[, "elpd"]
    }
    expect_equal(vs_indep$summaries$ref$lppd, lppd_ref_ch2,
                 tolerance = 1e2 * .Machine$double.eps, info = tstsetup)
  }
})

## refit_prj --------------------------------------------------------------

test_that("`refit_prj` works", {
  skip_if_not(run_vs)
  if (run_more) {
    tstsetups <- names(args_vs)
  } else {
    tstsetups <- kept_tst("vs", grep("\\.glm\\.", names(args_vs),
                                     value = TRUE), 1)
  }
  for (tstsetup in kept_tst("vs", tstsetups)) {
    args_vs_i <- args_vs[[tstsetup]]
    args_vs_i$refit_prj <- FALSE
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    vs_reuse <- suppressWarnings(do.call(varsel, c(
      list(object = get_ref(args_vs_i$tstsetup_ref)),
      excl_nonargs(args_vs_i)
    )))
    mod_crr <- args_vs_i$mod_nm
    fam_crr <- args_vs_i$fam_nm
    prj_crr <- args_vs_i$prj_nm
    meth_exp_crr <- args_vs_i$method %||% "forward"
    extra_tol_crr <- 1.1
    if (meth_exp_crr == "L1" &&
        any(grepl(":", ranking(vs_reuse)[["fulldata"]]))) {
      ### Testing for non-increasing element `ce` (for increasing model size)
      ### doesn't make sense if the ranking of predictors involved in
      ### interactions has been changed, so we choose a higher `extra_tol`:
      extra_tol_crr <- 1.2
      ###
    }
    vsel_tester(
      vs_reuse,
      refmod_expected = get_ref(args_vs_i$tstsetup_ref),
      prd_trms_len_expected = args_vs_i$nterms_max,
      method_expected = meth_exp_crr,
      refit_prj_expected = FALSE,
      search_terms_expected = args_vs_i$search_terms,
      search_trms_empty_size =
        length(args_vs_i$search_terms) &&
        all(grepl("\\+", args_vs_i$search_terms)),
      search_control_expected = args_vs_i[c("avoid.increase")],
      extra_tol = extra_tol_crr,
      info_str = tstsetup
    )
  }
})

## Warning for full Gaussian multilevel models ----------------------------

if (run_more) {
  test_that(paste(
    "the warning for full Gaussian multilevel models is thrown correctly"
  ), {
    skip_if_not(run_vs)
    # The default option `projpred.full_size_ref` avoids the projection onto
    # the full model (see test_full_size_ref.R):
    withr::local_options(list(projpred.warn_instable_projections = NULL,
                              projpred.full_size_ref = FALSE))
    tstsetups <- names(args_vs)
    pick_these <- sapply(tstsetups, function(tstsetup) {
      refmod_i <- get_ref(args_vs[[tstsetup]]$tstsetup_ref)
      return(
        (refmod_i$family$family == "gaussian" || refmod_i$family$for_latent) &&
          is.null(args_vs[[tstsetup]]$search_terms)
      )
    })
    tstsetups <- tstsetups[pick_these]
    skip_if_not(length(tstsetups) > 0)
    for (tstsetup in kept_tst("vs", tstsetups)) {
      args_vs_i <- args_vs[[tstsetup]]
      # The group-level terms of an rstanarm::stan_gamm4() fit are not in
      # `args_fit[[...]]$formula`, so use the reference model formula:
      if (identical(args_vs_i$nterms_max, unname(ntermss[args_vs_i$mod_nm])) &&
          formula_contains_group_terms(
            get_ref(args_vs_i$tstsetup_ref)$formula
          )) {
        warn_expected <- "the projection onto the full model can be instable"
      } else {
        warn_expected <- NA
      }
      args_vs_i$refit_prj <- FALSE
      expect_warning(
        vs_tmp <- do.call(varsel, c(
          list(object = get_ref(args_vs_i$tstsetup_ref)),
          excl_nonargs(args_vs_i)
        )),
        warn_expected,
        info = tstsetup
      )
    }
  })
}

## Message when cutting off the search ------------------------------------

if (run_more) {
  test_that("the message when cutting off the search is thrown correctly", {
    skip_if_not(run_vs)
    skip_if_not_installed("rstanarm")
    withr::local_options(list(projpred.mssg_cut_search = NULL))
    dat_gauss <- data.frame(y = df_gaussian$y, df_gaussian$x)
    stopifnot(sum(grepl("^X", names(dat_gauss))) > 19)
    fit_exceed <- suppressWarnings(rstanarm::stan_glm(
      y ~ ., family = gaussian(), data = dat_gauss, QR = TRUE, chains = 1,
      iter = 500, refresh = 0, seed = 9876
    ))
    fit_not_exceed <- suppressWarnings(rstanarm::stan_glm(
      y ~ . - X20, family = gaussian(), data = dat_gauss, QR = TRUE, chains = 1,
      iter = 500, refresh = 0, seed = 9876
    ))
    for (nterms_max_i in list(NULL, 0, 20)) {
      if (is.null(nterms_max_i)) {
        mssg_expected <- "Cutting off the search at size 19\\."
      } else {
        mssg_expected <- NA
      }
      expect_message(
        vs_tmp <- varsel(
          fit_exceed, method = "forward", nterms_max = nterms_max_i,
          nclusters = 1, refit_prj = FALSE, seed = 5555, verbose = FALSE
        ),
        mssg_expected,
        info = paste("fit_exceed, nterms_max =", nterms_max_i %||% "NULL")
      )
      expect_message(
        vs_tmp <- varsel(
          fit_not_exceed, method = "forward", nterms_max = nterms_max_i,
          nclusters = 1, refit_prj = FALSE, seed = 5555, verbose = FALSE
        ),
        NA,
        info = paste("fit_not_exceed, nterms_max =", nterms_max_i %||% "NULL")
      )
    }
  })
}

## Regularization ---------------------------------------------------------

# In fact, `regul` is already checked in `test_project.R`, so the `regul` tests
# could be omitted here since varsel() and cv_varsel() also pass `regul` to
# proj_to_submodl() (usually via perf_eval(), just like project()). This doesn't
# hold for L1 search, though. So for L1 search, the `regul` tests are still
# needed.

test_that(paste(
  "for GLMs with L1 search, `regul` only has an effect on prediction, not on",
  "selection"
), {
  skip_if_not(run_vs)
  regul_tst <- c(regul_default, 1e-1, 1e2)
  stopifnot(regul_tst[1] == regul_default)
  stopifnot(all(diff(regul_tst) > 0))
  # Output elements of `vsel` objects that may be influenced by `regul`:
  vsel_nms_regul <- c("summaries", "ce")
  vsel_nms_regul_opt <- character()
  # The setups that should be tested:
  tstsetups <- grep("\\.glm\\..*\\.L1\\.", names(args_vs), value = TRUE)
  for (tstsetup in kept_tst("vs", tstsetups)) {
    args_vs_i <- args_vs[[tstsetup]]
    m_max <- args_vs_i$nterms_max + 1L
    ssq_regul_prd <- array(dim = c(length(regul_tst), m_max))
    for (j in seq_along(regul_tst)) {
      if (regul_tst[j] == regul_default) {
        vs_regul <- get_vs(tstsetup)
      } else {
        vs_regul <- do.call(varsel, c(
          list(object = get_ref(args_vs_i$tstsetup_ref),
               regul = regul_tst[j]),
          excl_nonargs(args_vs_i)
        ))
        vsel_tester(
          vs_regul,
          refmod_expected = get_ref(args_vs_i$tstsetup_ref),
          prd_trms_len_expected = args_vs_i$nterms_max,
          method_expected = "L1",
          info_str = tstsetup
        )
        # Expect equality for all components not related to `regul`:
        expect_equal(vs_regul[setdiff(vsel_nms, vsel_nms_regul)],
                     get_vs(tstsetup)[setdiff(vsel_nms, vsel_nms_regul)],
                     info = paste(tstsetup, j, sep = "__"))
        # Expect inequality for the elements related to `regul` (the elements
        # from `vsel_nms_regul_opt` can be, but don't need to be differing):
        for (vsel_nm in setdiff(vsel_nms_regul, vsel_nms_regul_opt)) {
          expect_false(isTRUE(all.equal(vs_regul[[vsel_nm]],
                                        get_vs(tstsetup)[[vsel_nm]])),
                       info = paste(tstsetup, j, vsel_nm, sep = "__"))
        }
      }
      # Check the inequality of the prediction components in detail: Expect a
      # reduction of the sum of the squared coefficients (excluding the
      # intercept) for increasing `regul`:
      for (m in seq_len(m_max)) {
        # Since varsel() doesn't output object `p_sub`, use the linear predictor
        # here (instead of the coefficients themselves, which would only be
        # accessible from `p_sub`):
        mu_jm_regul <- vs_regul$refmodel$family$linkfun(
          vs_regul$summaries$sub[[m]]$mu
        )
        if (grepl("\\.with_offs", tstsetup)) {
          mu_jm_regul <- mu_jm_regul - offs_tst
        }
        # In fact, `sum((mu - offset - intercept)^2)` would make more sense than
        # `var(mu - offset) = sum((mu - offset - mean(mu - offset))^2)` but
        # since varsel() doesn't output object `p_sub`, the intercept from the
        # prediction is not accessible here.
        ssq_regul_prd[j, m] <- var(mu_jm_regul)
      }
    }
    # For the intercept-only model, the linear predictor consists only
    # of the intercept, so we expect no variation in `mu_jm_regul`:
    expect_all_true_tst(ssq_regul_prd[, 1] <= 1e-5, info = tstsetup)
    # All other (i.e., not intercept-only) models:
    for (j in seq_len(dim(ssq_regul_prd)[1])[-1]) {
      for (m in seq_len(dim(ssq_regul_prd)[2])[-1]) {
        expect_lt(ssq_regul_prd[!!j, !!m], ssq_regul_prd[j - 1, m])
      }
    }
  }
})

test_that(paste(
  "for GLMs with forward search, `regul` has an expected effect on selection",
  "as well as on prediction"
), {
  skip_if_not(run_vs)
  regul_tst <- c(regul_default, 1e-1, 1e2)
  stopifnot(regul_tst[1] == regul_default)
  stopifnot(all(diff(regul_tst) > 0))
  tstsetups <- setdiff(
    grep("\\.glm\\.", names(args_vs), value = TRUE),
    grep("\\.glm\\..*\\.L1\\.", names(args_vs), value = TRUE)
  )
  tstsetups <- grep(fam_nms_aug_regex, tstsetups, value = TRUE, invert = TRUE)
  for (tstsetup in kept_tst("vs", tstsetups)) {
    args_vs_i <- args_vs[[tstsetup]]
    m_max <- args_vs_i$nterms_max + 1L
    if (length(args_vs_i$search_terms) &&
        all(grepl("\\+", args_vs_i$search_terms))) {
      # This is the "empty_size" setting, so we have to subtract the skipped
      # model size (see issue #307):
      m_max <- m_max - 1L
    }
    ncl_crr <- args_vs_i$nclusters
    ssq_regul_sel_alpha <- array(dim = c(length(regul_tst), m_max, ncl_crr))
    ssq_regul_sel_beta <- array(dim = c(length(regul_tst), m_max, ncl_crr))
    ssq_regul_prd <- array(dim = c(length(regul_tst), m_max))
    for (j in seq_along(regul_tst)) {
      if (regul_tst[j] == regul_default) {
        vs_regul <- get_vs(tstsetup)
      } else {
        vs_regul <- do.call(varsel, c(
          list(object = get_ref(args_vs_i$tstsetup_ref),
               regul = regul_tst[j]),
          excl_nonargs(args_vs_i)
        ))
        vsel_tester(
          vs_regul,
          refmod_expected = get_ref(args_vs_i$tstsetup_ref),
          prd_trms_len_expected = args_vs_i$nterms_max,
          method_expected = "forward",
          search_terms_expected = args_vs_i$search_terms,
          search_trms_empty_size =
            length(args_vs_i$search_terms) &&
            all(grepl("\\+", args_vs_i$search_terms)),
          search_control_expected = c(args_vs_i[c("avoid.increase")],
                                      list(regul = regul_tst[j])),
          info_str = tstsetup
        )
      }
      for (m in seq_len(m_max)) {
        # Selection:
        outdmin_jm_regul <- vs_regul$search_path$outdmins[[m]]
        if (ncl_crr == 1) {
          outdmin_jm_regul <- list(outdmin_jm_regul)
        } else {
          stopifnot(identical(ncl_crr, length(outdmin_jm_regul)))
        }
        for (nn in seq_len(ncl_crr)) {
          stopifnot(length(outdmin_jm_regul[[nn]]$alpha) == 1)
          ssq_regul_sel_alpha[j, m, nn] <- outdmin_jm_regul[[nn]]$alpha^2
          if (length(outdmin_jm_regul[[nn]]$beta) > 0) {
            ssq_regul_sel_beta[j, m, nn] <- sum(outdmin_jm_regul[[nn]]$beta^2)
          }
        }
        # Prediction:
        # Since varsel() doesn't output object `p_sub`, use the linear predictor
        # here (instead of the coefficients themselves, which would only be
        # accessible from `p_sub`):
        mu_jm_regul <- vs_regul$summaries$sub[[m]]$mu
        if (args_vs_i$prj_nm == "augdat") {
          mu_jm_regul <- augvec2augmat(mu_jm_regul)
        }
        mu_jm_regul <- vs_regul$refmodel$family$linkfun(mu_jm_regul)
        if (grepl("\\.with_offs", tstsetup)) {
          mu_jm_regul <- mu_jm_regul - offs_tst
        }
        # In fact, `sum((mu - offset - intercept)^2)` would make more sense than
        # `var(mu - offset) = sum((mu - offset - mean(mu - offset))^2)` but
        # since varsel() doesn't output object `p_sub`, the intercept from the
        # prediction is not accessible here.
        if (args_vs_i$prj_nm == "augdat") {
          # Take the maximum variance across the response categories (i.e., the
          # worst-case scenario):
          mu_jm_regul <- augmat2arr(mu_jm_regul)
          mu_jm_regul <- matrix(mu_jm_regul,
                                nrow = dim(mu_jm_regul)[1],
                                ncol = dim(mu_jm_regul)[2])
          var_jm_regul <- max(apply(mu_jm_regul, 2, var))
        } else {
          var_jm_regul <- var(mu_jm_regul)
        }
        ssq_regul_prd[j, m] <- var_jm_regul
      }
    }
    # Selection:
    # For the intercept-only model:
    for (nn in seq_len(dim(ssq_regul_sel_alpha)[3])) {
      expect_length(unique(ssq_regul_sel_alpha[, 1, !!nn]), 1)
    }
    expect_all_true_tst(is.na(ssq_regul_sel_beta[, 1, ]), info = tstsetup)
    # All other (i.e., not intercept-only) models (note: as discussed at issue
    # #169, the intercept is not tested here to stay the same):
    ssq_regul_sel_beta_cond <- array(
      dim = dim(ssq_regul_sel_beta) + c(-1L, -1L, 0L)
    )
    for (j in seq_len(dim(ssq_regul_sel_beta)[1])[-1]) {
      for (m in seq_len(dim(ssq_regul_sel_beta)[2])[-1]) {
        for (nn in seq_len(dim(ssq_regul_sel_beta)[3])) {
          ssq_regul_sel_beta_cond[j - 1, m - 1, nn] <-
            ssq_regul_sel_beta[j, m, nn] < ssq_regul_sel_beta[j - 1, m, nn]
        }
      }
    }
    expect_all_true_tst(ssq_regul_sel_beta_cond, info = tstsetup)
    # Prediction:
    # For the intercept-only model, the linear predictor consists only
    # of the intercept, so we expect no variation in `mu_jm_regul`:
    expect_all_true_tst(ssq_regul_prd[, 1] <= 1e-12, info = tstsetup)
    # All other (i.e., not intercept-only) models:
    for (j in seq_len(dim(ssq_regul_prd)[1])[-1]) {
      for (m in seq_len(dim(ssq_regul_prd)[2])[-1]) {
        expect_lt(ssq_regul_prd[!!j, !!m], ssq_regul_prd[j - 1, m])
      }
    }
  }
})

## Penalty ----------------------------------------------------------------

test_that("`penalty` of invalid length fails", {
  skip_if_not(run_vs)
  tstsetups <- grep("\\.L1\\.", names(args_vs), value = TRUE)
  for (tstsetup in kept_tst("vs", tstsetups)) {
    args_vs_i <- args_vs[[tstsetup]]
    formul_crr <- get_formul_from_fit(get_fit(args_vs_i$tstsetup_fit))
    formul_crr <- rm_addresp(formul_crr)
    penal_possbl <- get_penal_possbl(formul_crr)
    len_penal <- length(penal_possbl)
    # The `penalty` objects to be tested:
    penal_tst <- list(rep(1, len_penal + 1), rep(1, len_penal - 1))
    for (penal_crr in penal_tst) {
      expect_error(
        do.call(varsel, c(
          list(object = get_ref(args_vs_i$tstsetup_ref),
               penalty = penal_crr),
          excl_nonargs(args_vs_i)
        )),
        paste0("^Incorrect length of penalty vector \\(should be ",
               len_penal, "\\)\\.$"),
        info = paste(tstsetup, which(sapply(penal_tst, identical, penal_crr)),
                     sep = "__")
      )
    }
  }
})

test_that("for forward search, `penalty` has no effect", {
  skip_if_not(run_vs)
  penal_tst <- 2
  tstsetups <- grep("\\.L1\\.", names(args_vs), value = TRUE, invert = TRUE)
  # To save time:
  if (!run_more) {
    tstsetups <- kept_tst("vs", tstsetups, 1)
  }
  for (tstsetup in kept_tst("vs", tstsetups)) {
    args_vs_i <- args_vs[[tstsetup]]
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    vs_penal <- suppressWarnings(do.call(varsel, c(
      list(object = get_ref(args_vs_i$tstsetup_ref),
           penalty = penal_tst),
      excl_nonargs(args_vs_i)
    )))
    vs_penal$args_search["penalty"] <- list(NULL)
    expect_equal(vs_penal, get_vs(tstsetup), info = tstsetup)
  }
})

test_that("for L1 search, `penalty` has an expected effect", {
  skip_if_not(run_vs)
  tstsetups <- grep("\\.L1\\.", names(args_vs), value = TRUE)
  for (tstsetup in kept_tst("vs", tstsetups)) {
    args_vs_i <- args_vs[[tstsetup]]

    formul_crr <- get_formul_from_fit(get_fit(args_vs_i$tstsetup_fit))
    formul_crr <- rm_addresp(formul_crr)
    penal_possbl <- get_penal_possbl(formul_crr)
    len_penal <- length(penal_possbl)
    penal_crr <- rep(1, len_penal)
    stopifnot(len_penal >= 3)
    # TODO: This test should be extended to also test the case where a
    # categorical predictor (more precisely, one of its dummy variables) or a
    # poly() term (more precisely, one of its lower-order terms resulting from
    # the expansion of the poly() term) gets zero or infinite penalty. For now,
    # the following code ensures that no categorical predictors and no poly()
    # terms get zero or infinite penalty.
    idx_cat <- grep("xca\\.", penal_possbl)
    idx_poly <- grep("poly[m]*\\(", penal_possbl)
    # Two predictors without cost:
    idx_penal_0 <- head(setdiff(seq_along(penal_crr),
                                c(idx_cat, idx_poly)),
                        2)
    stopifnot(length(idx_penal_0) == 2)
    # One predictor with infinite penalty:
    idx_penal_Inf <- head(setdiff(seq_along(penal_crr),
                                  c(idx_penal_0, idx_cat, idx_poly)),
                          1)
    stopifnot(length(idx_penal_Inf) == 1)
    penal_crr[idx_penal_0] <- 0
    penal_crr[idx_penal_Inf] <- Inf

    vs_penal <- do.call(varsel, c(
      list(object = get_ref(args_vs_i$tstsetup_ref),
           penalty = penal_crr),
      excl_nonargs(args_vs_i, nms_excl_add = "nterms_max")
    ))
    nterms_max_crr <- count_terms_in_formula(formul_crr) - 1L
    vsel_tester(
      vs_penal,
      refmod_expected = get_ref(args_vs_i$tstsetup_ref),
      prd_trms_len_expected = nterms_max_crr,
      method_expected = "L1",
      penalty_expected = penal_crr,
      info_str = tstsetup
    )
    # Check that the variables with no cost are selected first and the ones
    # with infinite penalty last:
    prd_trms_penal <- vs_penal$predictor_ranking
    prd_trms_penal <- sub("(I\\(.*as\\.logical\\(.*\\)\\))", "\\1TRUE",
                          prd_trms_penal)
    expect_identical(prd_trms_penal[seq_along(idx_penal_0)],
                     penal_possbl[idx_penal_0],
                     info = tstsetup)
    expect_identical(rev(prd_trms_penal)[seq_along(idx_penal_Inf)],
                     rev(penal_possbl[idx_penal_Inf]),
                     info = tstsetup)
  }
})

## L1 search and interactions ---------------------------------------------

test_that("L1 search handles three-way (second-order) interactions correctly", {
  skip_if_not(run_vs)
  skip_if_not_installed("rstanarm")
  withr::local_options(list(projpred.warn_L1_interactions = TRUE))
  main_terms_in_ia <- c("xca.2", "xco.3", "xco.1")
  all_ias_split <- lapply(seq_along(main_terms_in_ia), combn,
                          x = main_terms_in_ia, simplify = FALSE)
  all_ias <- unlist(lapply(all_ias_split, function(ia_split) {
    lapply(ia_split, all_ia_perms, is_split = TRUE)
  }))
  trms_universe_split_bu <- trms_universe_split
  withr::defer(trms_universe_split <<- trms_universe_split_bu)
  trms_universe_split <<- union(trms_universe_split, all_ias)
  tstsetup <- head(grep("^rstanarm\\.glm\\.", names(args_fit), value = TRUE), 1)
  args_fit_i <- args_fit[[tstsetup]]
  stopifnot(!(args_fit_i$pkg_nm == "rstanarm" && args_fit_i$fam_nm == "cumul"))
  fit_fun_nm <- get_fit_fun_nm(args_fit_i)
  args_fit_i$formula <- update(args_fit_i$formula,
                               . ~ . + xca.2 * xco.3 * xco.1)
  fit <- suppressWarnings(do.call(
    get(fit_fun_nm, asNamespace(args_fit_i$pkg_nm)),
    excl_nonargs(args_fit_i)
  ))
  args_ref_i <- args_ref[[paste0(tstsetup, ".trad")]]
  refmod <- do.call(get_refmodel, c(
    list(object = fit),
    excl_nonargs(args_ref_i)
  ))
  args_vs_i <- args_vs[[paste0(tstsetup, ".trad.L1.default_search_trms")]]
  args_vs_i$refit_prj <- FALSE
  args_vs_i$nterms_max <- NULL
  expect_warning(
    vs <- do.call(varsel, c(
      list(object = refmod),
      excl_nonargs(args_vs_i)
    )),
    "was selected before all.+lower-order interaction terms have been selected",
    info = tstsetup
  )
  vsel_tester(
    vs,
    refmod_expected = refmod,
    prd_trms_len_expected = count_terms_in_formula(refmod$formula) - 1L,
    method_expected = "L1",
    refit_prj_expected = FALSE,
    ### Testing for non-increasing element `ce` (for increasing model size)
    ### doesn't make sense if the ranking of predictors involved in interactions
    ### has been changed, so we choose a higher `extra_tol` than by default:
    extra_tol = 1.2,
    ###
    info_str = tstsetup
  )
  rk <- ranking(vs)[["fulldata"]]
  expect_true(
    all(sapply(grep(":", rk), function(ia_idx) {
      main_terms_in_ia <- strsplit(rk[ia_idx], ":")[[1]]
      all_ias_split <- lapply(seq_len(length(main_terms_in_ia) - 1L), combn,
                              x = main_terms_in_ia, simplify = FALSE)
      ias_lower <- unlist(lapply(all_ias_split, function(ia_split) {
        lapply(ia_split, all_ia_perms, is_split = TRUE)
      }))
      return(all(which(rk %in% ias_lower) < ia_idx))
    })),
    info = tstsetup
  )
})

## search_terms -----------------------------------------------------------

test_that(paste(
  "including all terms in `search_terms` gives the same results as the default",
  "`search_terms`"
), {
  skip_if_not(run_vs)
  tstsetups <- grep("\\.alltrms", names(args_vs), value = TRUE)
  for (tstsetup in kept_tst("vs", tstsetups)) {
    tstsetup_default <- sub("\\.alltrms", "\\.default_search_trms", tstsetup)
    if (!tstsetup_default %in% names(args_vs) ||
        is_dropped_tst("vs", tstsetup_default)) next
    vs_search_terms <- get_vs(tstsetup)
    vs_search_terms$args_search["search_terms"] <- list(NULL)
    expect_identical(vs_search_terms, get_vs(tstsetup_default), info = tstsetup)
  }
})

test_that(paste(
  "forcing the inclusion of a term in the candidate models via `search_terms`",
  "works as expected"
), {
  skip_if_not(run_vs)
  tstsetups <- grep("\\.fixed", names(args_vs), value = TRUE)
  for (tstsetup in kept_tst("vs", tstsetups)) {
    # In principle, `search_trms_tst$fixed$search_terms[1]` could be used
    # instead of `"xco.1"`, but that would seem like the forced term always has
    # to come first in `search_terms` (which is not the case):
    expect_identical(get_vs(tstsetup)$predictor_ranking[1], "xco.1",
                     info = tstsetup)
  }
})

test_that(paste(
  "forcing the exclusion of a term in the candidate models via `search_terms`",
  "works as expected"
), {
  skip_if_not(run_vs)
  tstsetups <- grep("\\.excluded", names(args_vs), value = TRUE)
  for (tstsetup in kept_tst("vs", tstsetups)) {
    expect_false("xco.1" %in% get_vs(tstsetup)$predictor_ranking,
                 info = tstsetup)
  }
})

test_that(paste(
  "forcing the skipping of a model size via `search_terms` works as expected"
), {
  skip_if_not(run_vs)
  tstsetups <- grep("\\.empty_size", names(args_vs), value = TRUE)
  for (tstsetup in kept_tst("vs", tstsetups)) {
    rk_fulldata_out <- get_vs(tstsetup)$predictor_ranking
    expect_true(grepl("\\+", rk_fulldata_out[1]) &&
                  !any(grepl("\\+", rk_fulldata_out[-1])),
                info = tstsetup)
  }
})

## varsel.vsel() ----------------------------------------------------------

test_that("varsel.vsel() works for `vsel` objects from varsel()", {
  skip_if_not(run_vs)
  tstsetups <- names(args_vs)
  if (!run_more) {
    tstsetups <- kept_tst("vs", tstsetups, 1)
  }
  for (tstsetup in kept_tst("vs", tstsetups)) {
    vs_eval <- varsel(get_vs(tstsetup), refit_prj = FALSE, verbose = FALSE,
                      seed = seed2_tst)
    tstsetup_ref <- args_vs[[tstsetup]]$tstsetup_ref
    meth_exp_crr <- args_vs[[tstsetup]]$method %||% "forward"
    extra_tol_crr <- 1.1
    if (meth_exp_crr == "L1" &&
        any(grepl(":", ranking(vs_eval)[["fulldata"]]))) {
      ### Testing for non-increasing element `ce` (for increasing model size)
      ### doesn't make sense if the ranking of predictors involved in
      ### interactions has been changed, so we choose a higher `extra_tol`:
      extra_tol_crr <- 1.2
      ###
    }
    vsel_tester(
      vs_eval,
      refmod_expected = get_ref(tstsetup_ref),
      prd_trms_len_expected = args_vs[[tstsetup]]$nterms_max,
      method_expected = meth_exp_crr,
      refit_prj_expected = FALSE,
      search_terms_expected = args_vs[[tstsetup]]$search_terms,
      search_trms_empty_size =
        length(args_vs[[tstsetup]]$search_terms) &&
        all(grepl("\\+", args_vs[[tstsetup]]$search_terms)),
      search_control_expected = args_vs[[tstsetup]][c("avoid.increase")],
      extra_tol = extra_tol_crr,
      info_str = tstsetup
    )
  }
})

test_that("varsel.vsel() works for `vsel` objects from cv_varsel()", {
  skip_if_not(run_vs)
  skip_if_not(run_cvvs)
  tstsetup_counter <- 0L
  for (tstsetup in kept_tst("cvvs", names(args_cvvs))) {
    if (!run_more && tstsetup_counter > 0L) {
      next
    } else if (run_more && tstsetup_counter > 0L) {
      refit_prj_crr <- TRUE
      nclusters_pred_crr <- args_cvvs[[tstsetup]]$nclusters_pred - 1L
    } else {
      refit_prj_crr <- FALSE
      nclusters_pred_crr <- args_cvvs[[tstsetup]]$nclusters_pred
    }
    fam_crr <- args_cvvs[[tstsetup]]$fam_nm
    prj_crr <- args_cvvs[[tstsetup]]$prj_nm
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    vs_eval <- suppressWarnings(varsel(
      get_cvvs(tstsetup), refit_prj = refit_prj_crr,
      nclusters_pred = nclusters_pred_crr, verbose = FALSE, seed = seed2_tst
    ))
    tstsetup_ref <- args_cvvs[[tstsetup]]$tstsetup_ref
    meth_exp_crr <- args_cvvs[[tstsetup]]$method %||% "forward"
    vsel_tester(
      vs_eval,
      refmod_expected = get_ref(tstsetup_ref),
      prd_trms_len_expected = args_cvvs[[tstsetup]]$nterms_max,
      method_expected = meth_exp_crr,
      refit_prj_expected = refit_prj_crr,
      nprjdraws_eval_expected = if (!refit_prj_crr && meth_exp_crr == "L1") {
        1L
      } else if (!refit_prj_crr) {
        nclusters_tst
      } else {
        nclusters_pred_crr
      },
      search_terms_expected = args_cvvs[[tstsetup]]$search_terms,
      search_trms_empty_size =
        length(args_cvvs[[tstsetup]]$search_terms) &&
        all(grepl("\\+", args_cvvs[[tstsetup]]$search_terms)),
      search_control_expected = args_cvvs[[tstsetup]][c("avoid.increase")],
      info_str = tstsetup
    )
    tstsetup_counter <- tstsetup_counter + 1L
  }
})

# cv_varsel() -------------------------------------------------------------

test_that(paste(
  "`object` of class `refmodel` and arguments `method`, `cv_method`,",
  "`nterms_max`, `nclusters`, and `nclusters_pred` work"
), {
  skip_if_not(run_cvvs)
  for (tstsetup in kept_tst("cvvs", names(args_cvvs))) {
    mod_crr <- args_cvvs[[tstsetup]]$mod_nm
    fam_crr <- args_cvvs[[tstsetup]]$fam_nm
    prj_crr <- args_cvvs[[tstsetup]]$prj_nm
    meth_exp_crr <- args_cvvs[[tstsetup]]$method %||% "forward"
    vsel_tester(
      get_cvvs(tstsetup),
      with_cv = TRUE,
      refmod_expected = get_ref(args_cvvs[[tstsetup]]$tstsetup_ref),
      cvfits_expected = if (identical(args_cvvs[[tstsetup]]$cv_method,
                                      "kfold")) {
        get_cvfits(args_cvvs[[tstsetup]]$tstsetup_ref)
      } else {
        get_ref(args_cvvs[[tstsetup]]$tstsetup_ref)$cvfits
      },
      prd_trms_len_expected = args_cvvs[[tstsetup]]$nterms_max,
      method_expected = meth_exp_crr,
      cv_method_expected = args_cvvs[[tstsetup]]$cv_method,
      nloo_expected = args_cvvs[[tstsetup]]$nloo,
      valsearch_expected = args_cvvs[[tstsetup]]$validate_search,
      search_terms_expected = args_cvvs[[tstsetup]]$search_terms,
      search_trms_empty_size =
        length(args_cvvs[[tstsetup]]$search_terms) &&
        all(grepl("\\+", args_cvvs[[tstsetup]]$search_terms)),
      search_control_expected = args_cvvs[[tstsetup]][c("avoid.increase")],
      info_str = tstsetup
    )
  }
})

test_that("invalid `object` fails", {
  expect_error(cv_varsel(rnorm(5)),
               "^no applicable method for")
})

test_that("invalid `method` fails", {
  skip_if_no_setups(args_ref)
  for (tstsetup in kept_tst("ref", names(args_ref))) {
    expect_error(cv_varsel(get_ref(tstsetup), method = "k-fold"),
                 paste0("^`method` must be one of \"forward\" or \"L1\", ",
                        "not \"k-fold\"\\."),
                 info = tstsetup)
    if (args_ref[[tstsetup]]$mod_nm != "glm") {
      expect_error(cv_varsel(get_ref(tstsetup), method = "L1"),
                   paste("^L1 search is only supported for reference models",
                         "without multilevel and without additive",
                         "\\(\"smoothing\"\\) terms\\.$"),
                   info = tstsetup)
    }
    if (args_ref[[tstsetup]]$mod_nm == "glm" &&
        args_ref[[tstsetup]]$prj_nm == "augdat") {
      expect_error(cv_varsel(get_ref(tstsetup), method = "L1"),
                   paste("^Currently, the augmented-data projection may not be",
                         "combined with an L1 search\\.$"),
                   info = tstsetup)
    }
  }
})

test_that("invalid `cv_method` fails", {
  skip_if_no_setups(args_ref)
  for (tstsetup in kept_tst("ref", names(args_ref))) {
    expect_error(cv_varsel(get_ref(tstsetup), cv_method = "k-fold"),
                 paste0("^`cv_method` must be one of \"LOO\" or ",
                        "\"kfold\", not \"k-fold\"\\."),
                 info = tstsetup)
  }
})

test_that("`seed` works (and restores the RNG state afterwards)", {
  skip_if_not(run_cvvs)
  # To save time:
  tstsetups <- union(
    grep("\\.glm\\.gauss.*\\.default_search_trms", names(args_cvvs),
         value = TRUE),
    # Important for testing get_refmodel.brmsfit()'s internal `kfold_seed` (and
    # also `refprd_seed` if we are lucky and get a fold which separates out at
    # least one group):
    grep("^brms\\.(glmm|gamm)\\..*\\.kfold", names(args_cvvs), value = TRUE)
  )
  for (tstsetup in kept_tst("cvvs", tstsetups)) {
    args_cvvs_i <- args_cvvs[[tstsetup]]
    cvvs_orig <- get_cvvs(tstsetup)
    rand_orig <- runif(1) # Just to advance `.Random.seed[2]`.
    .Random.seed_repr1 <- .Random.seed
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    cvvs_repr <- suppressWarnings(do.call(cv_varsel, c(
      list(object = get_ref(args_cvvs_i$tstsetup_ref),
           cvfits = if (identical(args_cvvs_i$cv_method, "kfold")) {
             get_cvfits(args_cvvs_i$tstsetup_ref)
           } else {
             get_ref(args_cvvs_i$tstsetup_ref)$cvfits # should be `NULL`
           }),
      excl_nonargs(args_cvvs_i)
    )))
    .Random.seed_repr2 <- .Random.seed
    rand_new <- runif(1) # Just to advance `.Random.seed[2]`.
    # Expected equality:
    expect_equal(cvvs_repr, cvvs_orig, info = tstsetup)
    expect_equal(.Random.seed_repr2, .Random.seed_repr1, info = tstsetup)
    # Expected inequality:
    expect_false(isTRUE(all.equal(rand_new, rand_orig)), info = tstsetup)
  }
})

## refit_prj --------------------------------------------------------------

test_that("`refit_prj` works", {
  skip_if_not(run_cvvs)
  if (run_more) {
    tstsetups <- names(args_cvvs)
  } else {
    tstsetups <- kept_tst("cvvs", grep("\\.glm\\.", names(args_cvvs),
                                       value = TRUE), 1)
  }
  for (tstsetup in kept_tst("cvvs", tstsetups)) {
    args_cvvs_i <- args_cvvs[[tstsetup]]
    if (identical(args_cvvs_i$cv_method, "kfold") &&
        isFALSE(args_cvvs_i$validate_search)) {
      # K-fold CV with `validate_search = FALSE` does not allow to specify
      # `refit_prj = FALSE`:
      next
    }
    if (identical(args_cvvs_i$cv_method, "kfold") &&
        is_dropped_tst("cvfits", args_cvvs_i$tstsetup_ref)) {
      # The K-fold fits of this reference model are dropped:
      next
    }
    args_cvvs_i$refit_prj <- FALSE
    cvvs_reuse <- suppressWarnings(do.call(cv_varsel, c(
      list(object = get_ref(args_cvvs_i$tstsetup_ref),
           cvfits = if (identical(args_cvvs_i$cv_method, "kfold")) {
             get_cvfits(args_cvvs_i$tstsetup_ref)
           } else {
             get_ref(args_cvvs_i$tstsetup_ref)$cvfits # should be `NULL`
           }),
      excl_nonargs(args_cvvs_i)
    )))
    mod_crr <- args_cvvs_i$mod_nm
    fam_crr <- args_cvvs_i$fam_nm
    prj_crr <- args_cvvs_i$prj_nm
    meth_exp_crr <- args_cvvs_i$method %||% "forward"
    vsel_tester(
      cvvs_reuse,
      with_cv = TRUE,
      refmod_expected = get_ref(args_cvvs_i$tstsetup_ref),
      cvfits_expected = if (identical(args_cvvs_i$cv_method, "kfold")) {
        get_cvfits(args_cvvs_i$tstsetup_ref)
      } else {
        get_ref(args_cvvs_i$tstsetup_ref)$cvfits
      },
      prd_trms_len_expected = args_cvvs_i$nterms_max,
      method_expected = meth_exp_crr,
      refit_prj_expected = FALSE,
      cv_method_expected = args_cvvs_i$cv_method,
      nloo_expected = args_cvvs_i$nloo,
      valsearch_expected = args_cvvs_i$validate_search,
      search_terms_expected = args_cvvs_i$search_terms,
      search_trms_empty_size =
        length(args_cvvs_i$search_terms) &&
        all(grepl("\\+", args_cvvs_i$search_terms)),
      search_control_expected = args_cvvs_i[c("avoid.increase")],
      info_str = tstsetup
    )
  }
})

## Message when cutting off the search ------------------------------------

if (run_more) {
  test_that("the message when cutting off the search is thrown correctly", {
    skip_if_not(run_vs)
    skip_if_not_installed("rstanarm")
    withr::local_options(list(projpred.mssg_cut_search = NULL))
    dat_gauss <- data.frame(y = df_gaussian$y, df_gaussian$x)
    stopifnot(sum(grepl("^X", names(dat_gauss))) > 19)
    fit_exceed <- suppressWarnings(rstanarm::stan_glm(
      y ~ ., family = gaussian(), data = dat_gauss, QR = TRUE, chains = 1,
      iter = 500, refresh = 0, seed = 9876
    ))
    fit_not_exceed <- suppressWarnings(rstanarm::stan_glm(
      y ~ . - X20, family = gaussian(), data = dat_gauss, QR = TRUE, chains = 1,
      iter = 500, refresh = 0, seed = 9876
    ))
    for (nterms_max_i in list(NULL, 0, 20)) {
      if (is.null(nterms_max_i)) {
        mssg_expected <- "Cutting off the search at size 19\\."
      } else {
        mssg_expected <- NA
      }
      expect_message(
        vs_tmp <- suppressWarnings(cv_varsel(
          fit_exceed, validate_search = FALSE, method = "forward",
          nterms_max = nterms_max_i, nclusters = 2, refit_prj = FALSE,
          seed = 5555, verbose = FALSE
        )),
        mssg_expected,
        info = paste("fit_exceed, nterms_max =", nterms_max_i %||% "NULL")
      )
      expect_message(
        vs_tmp <- suppressWarnings(cv_varsel(
          fit_not_exceed, validate_search = FALSE, method = "forward",
          nterms_max = nterms_max_i, nclusters = 2, refit_prj = FALSE,
          seed = 5555, verbose = FALSE
        )),
        NA,
        info = paste("fit_not_exceed, nterms_max =", nterms_max_i %||% "NULL")
      )
    }
  })
}

## nloo -------------------------------------------------------------------

test_that("invalid `nloo` fails", {
  skip_if_not(run_cvvs)
  tstsetups_nonkfold <- grep("\\.kfold", names(args_cvvs), value = TRUE,
                             invert = TRUE)
  valsearch_arg <- lapply(args_cvvs[tstsetups_nonkfold], "[[",
                          "validate_search")
  tstsetups_nonkfold <- tstsetups_nonkfold[!sapply(valsearch_arg, isFALSE)]
  skip_if(length(tstsetups_nonkfold) == 0)
  for (tstsetup in kept_tst("cvvs", tstsetups_nonkfold, 1)) {
    args_cvvs_i <- args_cvvs[[tstsetup]]
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    expect_error(
      suppressWarnings(do.call(cv_varsel, c(
        list(object = get_ref(args_cvvs_i$tstsetup_ref),
             nloo = -1),
        excl_nonargs(args_cvvs_i, nms_excl_add = "nloo")
      ))),
      "^`nloo` must be a whole number larger than or equal to 1",
      info = tstsetup
    )
  }
})

test_that(paste(
  "setting `nloo` at least as large as the number of observations doesn't",
  "change results"
), {
  skip_if_not(run_cvvs)
  nloo_tst <- nobsv + 1L
  tstsetups <- grep(
    "\\.glm\\.gauss\\..*\\.default_cvmeth\\.default_search_trms\\.default_nloo",
    names(args_cvvs), value = TRUE
  )
  valsearch_arg <- lapply(args_cvvs[tstsetups], "[[", "validate_search")
  tstsetups <- tstsetups[!sapply(valsearch_arg, isFALSE)]
  skip_if(length(tstsetups) == 0)
  for (tstsetup in kept_tst("cvvs", tstsetups)) {
    args_cvvs_i <- args_cvvs[[tstsetup]]
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    cvvs_nloo <- suppressWarnings(do.call(cv_varsel, c(
      list(object = get_ref(args_cvvs_i$tstsetup_ref),
           nloo = nloo_tst),
      excl_nonargs(args_cvvs_i)
    )))
    expect_equal(cvvs_nloo, get_cvvs(tstsetup), info = tstsetup)
  }
})

test_that("setting `nloo` smaller than the number of observations works", {
  skip_if_not(run_cvvs)
  # Output elements of `vsel` objects that may be influenced by `nloo`:
  vsel_nms_nloo <- c("summaries", "summaries_fast", "predictor_ranking_cv",
                     "nloo", "loo_inds", "ce", "psis_eval_diagnostics")
  # In general, elements `ce` and `summaries_fast` are affected as well
  # (because the PRNG state when doing the clustering for the performance
  # evaluation is different when `nloo` is smaller than the number of
  # observations compared to when `nloo` is equal to the number of
  # observations):
  vsel_nms_nloo_opt <- c("ce", "summaries_fast")
  # The setups that should be tested:
  tstsetups <- grep(
    "\\.default_cvmeth\\.default_search_trms\\.default_nloo",
    names(args_cvvs), value = TRUE
  )
  valsearch_arg <- lapply(args_cvvs[tstsetups], "[[", "validate_search")
  tstsetups <- tstsetups[!sapply(valsearch_arg, isFALSE)]
  skip_if(length(tstsetups) == 0)
  for (tstsetup in kept_tst("cvvs", tstsetups)) {
    args_cvvs_i <- args_cvvs[[tstsetup]]
    tstsetup_nloo <- sub("\\.default_nloo", "\\.subsmpl", tstsetup)
    stopifnot(tstsetup_nloo %in% names(args_cvvs))
    if (is_dropped_tst("cvvs", tstsetup_nloo)) next
    cvvs_nloo <- get_cvvs(tstsetup_nloo)
    # Expected equality for most elements with a few exceptions:
    vsel_nms_nloo_crr <- vsel_nms_nloo
    if (isFALSE(args_cvvs_i$validate_search)) {
      vsel_nms_nloo_crr <- setdiff(vsel_nms_nloo_crr, "predictor_ranking_cv")
    }
    expect_equal(cvvs_nloo[setdiff(vsel_nms, vsel_nms_nloo_crr)],
                 get_cvvs(tstsetup)[setdiff(vsel_nms, vsel_nms_nloo_crr)],
                 info = tstsetup)
    # Expected inequality for the exceptions (the elements from
    # `vsel_nms_nloo_opt` can be, but don't need to be differing):
    for (vsel_nm in setdiff(vsel_nms_nloo_crr, vsel_nms_nloo_opt)) {
      expect_false(isTRUE(all.equal(cvvs_nloo[[vsel_nm]],
                                    get_cvvs(tstsetup)[[vsel_nm]])),
                   info = paste(tstsetup, vsel_nm, sep = "__"))
    }
  }
})

## validate_search --------------------------------------------------------

test_that("`validate_search` works", {
  skip_if_not(run_cvvs)
  # Output elements of `vsel` objects that may be influenced by
  # `validate_search`:
  vsel_nms_valsearch <- c("validate_search", "summaries",
                          "summaries_fast", "ce",
                          "predictor_ranking_cv")
  # The setups that should be tested:
  tstsetups <- names(args_cvvs)
  if (!run_valsearch_always) {
    has_valsearch_true <- sapply(tstsetups, function(tstsetup_cvvs) {
      !isFALSE(args_cvvs[[tstsetup_cvvs]]$validate_search) &&
        (args_cvvs[[tstsetup_cvvs]]$nloo %||% nobsv) == nobsv
    })
    tstsetups <- tstsetups[has_valsearch_true]
  }
  suggsize_cond <- setNames(rep(NA, length(tstsetups)), nm = tstsetups)
  for (tstsetup in kept_tst("cvvs", tstsetups)) {
    args_cvvs_i <- args_cvvs[[tstsetup]]
    stopifnot(is.null(args_cvvs_i$validate_search) ||
                isTRUE(args_cvvs_i$validate_search))
    tstsetup_ref <- args_cvvs_i$tstsetup_ref
    mod_crr <- args_cvvs_i$mod_nm
    fam_crr <- args_cvvs_i$fam_nm
    prj_crr <- args_cvvs_i$prj_nm
    meth_exp_crr <- args_cvvs_i$method %||% "forward"
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    cvvs_valsearch <- suppressWarnings(do.call(cv_varsel, c(
      list(object = get_ref(args_cvvs_i$tstsetup_ref),
           validate_search = FALSE,
           cvfits = if (identical(args_cvvs_i$cv_method, "kfold")) {
             get_cvfits(args_cvvs_i$tstsetup_ref)
           } else {
             get_ref(args_cvvs_i$tstsetup_ref)$cvfits # should be `NULL`
           }),
      excl_nonargs(args_cvvs_i, nms_excl_add = "validate_search")
    )))
    vsel_tester(
      cvvs_valsearch,
      with_cv = TRUE,
      refmod_expected = get_ref(tstsetup_ref),
      cvfits_expected = if (identical(args_cvvs_i$cv_method, "kfold")) {
        get_cvfits(args_cvvs_i$tstsetup_ref)
      } else {
        get_ref(args_cvvs_i$tstsetup_ref)$cvfits
      },
      prd_trms_len_expected = args_cvvs_i$nterms_max,
      method_expected = meth_exp_crr,
      cv_method_expected = args_cvvs_i$cv_method,
      valsearch_expected = FALSE,
      search_terms_expected = args_cvvs_i$search_terms,
      search_trms_empty_size =
        length(args_cvvs_i$search_terms) &&
        all(grepl("\\+", args_cvvs_i$search_terms)),
      search_control_expected = args_cvvs_i[c("avoid.increase")],
      info_str = tstsetup
    )
    # Expected equality for most elements with a few exceptions:
    vsel_nms_valsearch_crr <- vsel_nms_valsearch
    if (identical(args_cvvs_i$cv_method, "kfold")) {
      vsel_nms_valsearch_crr <- setdiff(vsel_nms_valsearch_crr,
                                        c("ce", "summaries_fast"))
    }
    # Element `loo_perturb_alpha` differs only for LOO CV with
    # `refit_prj = TRUE`, so the test checks it separately. Element
    # `psis_eval_diagnostics` exists only without validated search (for LOO CV
    # with more than one projected draw), so it can differ:
    vsel_nms_eq <- setdiff(vsel_nms,
                           c(vsel_nms_valsearch_crr, "loo_perturb_alpha",
                             "psis_eval_diagnostics"))
    expect_equal(cvvs_valsearch[vsel_nms_eq], get_cvvs(tstsetup)[vsel_nms_eq],
                 info = tstsetup)
    # Without fold-wise searches, no search uses the weight perturbation:
    expect_identical(cvvs_valsearch$loo_perturb_alpha, Inf, info = tstsetup)
    expect_identical(cvvs_valsearch$summaries$ref,
                     get_cvvs(tstsetup)$summaries$ref,
                     info = tstsetup)
    # Expected inequality for the exceptions:
    for (vsel_nm in vsel_nms_valsearch_crr) {
      expect_false(isTRUE(all.equal(cvvs_valsearch[[vsel_nm]],
                                    get_cvvs(tstsetup)[[vsel_nm]])),
                   info = paste(tstsetup, vsel_nm, sep = "__"))
    }
    # Check the expected inequalities more specifically:
    # Without a validated search, we expect increased LPPDs (and consequently
    # also an increased ELPD) in the submodels (due to overfitting):
    tol_crr <- 2e-1
    # Allow for just a small proportion of extreme differences:
    prop_as_expected <- if (identical(args_cvvs_i$cv_method, "kfold")) {
      0.8
    } else {
      0.9
    }
    for (j in seq_along(cvvs_valsearch$summaries$sub)) {
      lppd_j <- get_cvvs(tstsetup)$summaries$sub[[j]]$lppd
      expect_true(mean(cvvs_valsearch$summaries$sub[[j]]$lppd >=
                         lppd_j - tol_crr) >=
                    prop_as_expected,
                  info = paste(tstsetup, j, sep = "__"))
    }
    # Again allow for just a small proportion of extreme differences:
    prop_sizes_as_expected <- if (identical(args_cvvs_i$cv_method, "kfold")) {
      0.5
    } else {
      1
    }
    expect_true(
      mean(
        summary(cvvs_valsearch)$perf_sub$elpd >=
          summary(get_cvvs(tstsetup))$perf_sub$elpd
      ) >= prop_sizes_as_expected,
      info = tstsetup
    )
    # Without a validated search, we expect overfitting in the suggested size:
    sgg_size_valsearch <- suggest_size(cvvs_valsearch, warnings = FALSE)
    sgg_size <- suggest_size(get_cvvs(tstsetup), warnings = FALSE)
    if (!is.na(sgg_size_valsearch) & !is.na(sgg_size)) {
      suggsize_cond[tstsetup] <- sgg_size_valsearch >= sgg_size
    }
  }
  if (!all(is.na(suggsize_cond))) {
    expect_true(mean(!suggsize_cond, na.rm = TRUE) <= 0.25)
  }
})

## Arguments specific to K-fold CV ----------------------------------------

test_that("invalid `K` fails", {
  skip_if_not(length(args_fit) > 0)
  refmod <- get_ref(names(args_ref)[1])
  expect_error(cv_varsel(refmod, cv_method = "kfold", K = 1),
               "^`K` must be a whole number larger than or equal to 2")
  expect_error(cv_varsel(refmod, cv_method = "kfold", K = 1000),
               "^`K` cannot exceed the number of observations\\.$")
  expect_error(cv_varsel(refmod, cv_method = "kfold", K = c(4, 9)),
               "^`K` must be a whole number")
  expect_error(cv_varsel(refmod, cv_method = "kfold", K = "a"),
               "^`K` must be a whole number")
  expect_error(cv_varsel(refmod, cv_method = "kfold", K = dat),
               "^`K` must be a whole number")
})

test_that(paste(
  "`cvfits` included in the `refmodel` object works for rstanarm reference",
  "models"
), {
  skip_if_not(run_cvvs)
  tstsetups <- grep("^rstanarm\\..*\\.kfold", names(args_cvvs), value = TRUE)
  if (!run_cvfits_all) {
    tstsetups_tmp <- kept_tst("cvvs",
                              grep("\\.glmm\\.", tstsetups, value = TRUE), 1)
    if (length(tstsetups_tmp) == 0) {
      tstsetups_tmp <- kept_tst("cvvs", tstsetups, 1)
    }
    tstsetups <- tstsetups_tmp
  }
  # Test setups for which rstanarm::kfold() fails (the skip at the end of this
  # test lists them):
  kfold_failed <- character()
  for (tstsetup in kept_tst("cvvs", tstsetups)) {
    args_cvvs_i <- args_cvvs[[tstsetup]]
    tstsetup_fit <- args_cvvs_i$tstsetup_fit
    mod_crr <- args_cvvs_i$mod_nm
    fam_crr <- args_cvvs_i$fam_nm
    prj_crr <- args_cvvs_i$prj_nm
    meth_exp_crr <- args_cvvs_i$method %||% "forward"
    fit_crr <- get_fit(tstsetup_fit)
    K_crr <- K_tst

    # Refit `K_crr` times (note: below, the seed for constructing `folds_vec`
    # had to be changed in some cases to avoid unfavorable PRNG situations,
    # leading to technical issues such as nonconvergence of the submodel fitter;
    # this is also tied to the value of `seed_tst`):
    if (grepl("\\.glmm\\.", tstsetup)) {
      # Perform a grouped K-fold CV to test an edge case where all observations
      # belonging to the same level of a variable with group-level effects are
      # in the same fold, so prediction is performed for new levels (see, e.g.,
      # brms's GitHub issue #1286):
      # Make the construction of the CV folds reproducible:
      folds_vec <- withr::with_seed(seed2_tst * 3L, {
        loo::kfold_split_grouped(K = K_crr, x = dat$z.1)
      })
    } else {
      folds_vec <- cv_folds(nobsv, K = K_crr, seed = seed2_tst)
    }
    # Additionally to suppressWarnings(), suppressMessages() could be used here
    # (but is not necessary since messages seem to be suppressed within
    # test_that()'s `code`); furthermore, try() is used because rstanarm
    # sometimes fails to refit:
    kfold_obj <- try(suppressWarnings(kfold(fit_crr,
                                            K = K_crr,
                                            folds = folds_vec,
                                            save_fits = TRUE,
                                            cores = 1)),
                     silent = TRUE)
    if (inherits(kfold_obj, "try-error")) {
      kfold_failed <- c(kfold_failed, paste0(
        tstsetup, " (", attr(kfold_obj, "condition")$message, ")"
      ))
      next
    }
    kfold_obj <- structure(kfold_obj$fits[, "fit"], folds = folds_vec)

    # Create `refmodel` object with `cvfits`:
    refmod_crr <- do.call(get_refmodel, c(
      list(object = fit_crr, cvfits = kfold_obj),
      excl_nonargs(args_ref[[args_cvvs_i$tstsetup_ref]])
    ))

    # Run cv_varsel():
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    cvvs_cvfits <- suppressWarnings(do.call(cv_varsel, c(
      list(object = refmod_crr),
      excl_nonargs(args_cvvs_i, nms_excl_add = "K")
    )))

    # Checks:
    vsel_tester(
      cvvs_cvfits,
      with_cv = TRUE,
      refmod_expected = refmod_crr,
      cvfits_expected = kfold_obj,
      prd_trms_len_expected = args_cvvs_i$nterms_max,
      method_expected = meth_exp_crr,
      cv_method_expected = "kfold",
      valsearch_expected = args_cvvs_i$validate_search,
      search_terms_expected = args_cvvs_i$search_terms,
      search_trms_empty_size =
        length(args_cvvs_i$search_terms) &&
        all(grepl("\\+", args_cvvs_i$search_terms)),
      info_str = tstsetup
    )
    # Expected equality for most elements with a few exceptions:
    # TODO: Currently, `ignore_function_env = TRUE` is needed. The reason is
    # probably that in the divergence minimizers, the projpred-extended family
    # is passed to argument `family` of the external model fitting functions
    # like lme4::glmer(). This should be fixed and then
    # `ignore_function_env = TRUE` should be removed.
    expect_equal(cvvs_cvfits[setdiff(vsel_nms, vsel_nms_cvfits)],
                 get_cvvs(tstsetup)[setdiff(vsel_nms, vsel_nms_cvfits)],
                 ignore_function_env = TRUE,
                 info = tstsetup)
    # Expected inequality for the exceptions (the elements from
    # `vsel_nms_cvfits_opt` can be, but don't need to be differing):
    for (vsel_nm in setdiff(vsel_nms_cvfits, vsel_nms_cvfits_opt)) {
      # Suppress warning
      # "longer object length is not a multiple of shorter object length":
      suppressWarnings(
        expect_false(isTRUE(all.equal(cvvs_cvfits[[vsel_nm]],
                                      get_cvvs(tstsetup)[[vsel_nm]])),
                     info = paste(tstsetup, vsel_nm, sep = "__"))
      )
    }
  }
  skip_if(length(kfold_failed) > 0,
          paste("rstanarm::kfold() failed for:",
                paste(kfold_failed, collapse = "; ")))
})

test_that(paste(
  "`cvfits` included in the `refmodel` object works for brms reference models"
), {
  skip_if_not(run_cvvs)
  skip_if_not(packageVersion("brms") >= "2.16.4")
  tstsetups <- grep("^brms\\..*\\.kfold", names(args_cvvs), value = TRUE)
  if (!run_cvfits_all) {
    tstsetups_tmp <- kept_tst("cvvs",
                              grep("\\.glmm\\.", tstsetups, value = TRUE), 1)
    if (length(tstsetups_tmp) == 0) {
      tstsetups_tmp <- kept_tst("cvvs", tstsetups, 1)
    }
    tstsetups <- tstsetups_tmp
  }
  for (tstsetup in kept_tst("cvvs", tstsetups)) {
    args_cvvs_i <- args_cvvs[[tstsetup]]
    tstsetup_fit <- args_cvvs_i$tstsetup_fit
    mod_crr <- args_cvvs_i$mod_nm
    fam_crr <- args_cvvs_i$fam_nm
    prj_crr <- args_cvvs_i$prj_nm
    meth_exp_crr <- args_cvvs_i$method %||% "forward"
    fit_crr <- get_fit(tstsetup_fit)
    K_crr <- K_tst

    # Refit `K_crr` times (note: below, the seed for constructing `folds_vec`
    # had to be changed in some cases to avoid unfavorable PRNG situations,
    # leading to technical issues such as nonconvergence of the submodel fitter;
    # this is also tied to the value of `seed_tst`):
    if (grepl("\\.glmm\\.", tstsetup)) {
      # Perform a grouped K-fold CV to test an edge case where all observations
      # belonging to the same level of a variable with group-level effects are
      # in the same fold, so prediction is performed for new levels (see, e.g.,
      # brms's GitHub issue #1286):
      # Make the construction of the CV folds reproducible:
      folds_vec <- withr::with_seed(seed2_tst + 10L, {
        loo::kfold_split_grouped(K = K_crr, x = dat$z.1)
      })
    } else if (grepl("\\.gam\\.", tstsetup)) {
      folds_vec <- cv_folds(nobsv, K = K_crr, seed = seed2_tst + 10L)
    } else {
      folds_vec <- cv_folds(nobsv, K = K_crr, seed = seed2_tst)
    }
    kfold_obj <- kfold(fit_crr,
                       K = K_crr,
                       folds = folds_vec,
                       save_fits = TRUE,
                       seed = seed_fit)
    kfold_obj <- structure(kfold_obj$fits[, "fit"], folds = folds_vec)

    # Create `refmodel` object with `cvfits`:
    refmod_crr <- do.call(get_refmodel, c(
      list(object = fit_crr, cvfits = kfold_obj),
      excl_nonargs(args_ref[[args_cvvs_i$tstsetup_ref]])
    ))

    # Run cv_varsel():
    cvvs_cvfits <- try(
      do.call(cv_varsel, c(
        list(object = refmod_crr),
        excl_nonargs(args_cvvs_i, nms_excl_add = "K")
      )),
      silent = TRUE
    )
    if (inherits(cvvs_cvfits, "try-error")) {
      message("Failure for `tstsetup = \"", tstsetup, "\"` in the brms ",
              "`cvfits` test. Error message: \"",
              attr(cvvs_cvfits, "condition")$message, "\"")
      # Check that this is a "pwrssUpdate" failure in lme4, so for solving this,
      # we would either need to tweak the lme4 tuning parameters manually (via
      # `...`) or change the data-generating mechanism here in the tests (to
      # obtain less extreme or more data):
      expect_true(grepl("pwrssUpdate", attr(cvvs_cvfits, "condition")$message),
                  info = tstsetup)
      # Furthermore, this should only occur in the `run_more = TRUE` case, so it
      # can be skipped (because there are enough other `tstsetups` for which
      # this works):
      expect_true(run_more, info = tstsetup)
      next
    }
    # Test the reproducibility of ref_predfun() when applied to new observations
    # (should be ensured by get_refmodel.brmsfit()'s internal `refprd_seed`):
    runif(1)
    cvvs_cvfits_repr <- do.call(cv_varsel, c(
      list(object = refmod_crr),
      excl_nonargs(args_cvvs_i, nms_excl_add = "K")
    ))

    # Checks:
    expect_equal(cvvs_cvfits, cvvs_cvfits_repr, info = tstsetup)
    vsel_tester(
      cvvs_cvfits,
      with_cv = TRUE,
      refmod_expected = refmod_crr,
      cvfits_expected = kfold_obj,
      prd_trms_len_expected = args_cvvs_i$nterms_max,
      method_expected = meth_exp_crr,
      cv_method_expected = "kfold",
      valsearch_expected = args_cvvs_i$validate_search,
      search_terms_expected = args_cvvs_i$search_terms,
      search_trms_empty_size =
        length(args_cvvs_i$search_terms) &&
        all(grepl("\\+", args_cvvs_i$search_terms)),
      search_control_expected = args_cvvs_i[c("avoid.increase")],
      info_str = tstsetup
    )
    # Expected equality for most elements with a few exceptions:
    # TODO: Currently, `ignore_function_env = TRUE` is needed. The reason is
    # probably that in the divergence minimizers, the projpred-extended family
    # is passed to argument `family` of the external model fitting functions
    # like lme4::glmer(). This should be fixed and then
    # `ignore_function_env = TRUE` should be removed.
    expect_equal(cvvs_cvfits[setdiff(vsel_nms, vsel_nms_cvfits)],
                 get_cvvs(tstsetup)[setdiff(vsel_nms, vsel_nms_cvfits)],
                 ignore_function_env = TRUE,
                 info = tstsetup)
    # Expected inequality for the exceptions (the elements from
    # `vsel_nms_cvfits_opt` can be, but don't need to be differing):
    for (vsel_nm in setdiff(vsel_nms_cvfits, vsel_nms_cvfits_opt)) {
      # Suppress warning
      # "longer object length is not a multiple of shorter object length":
      suppressWarnings(
        expect_false(isTRUE(all.equal(cvvs_cvfits[[vsel_nm]],
                                      get_cvvs(tstsetup)[[vsel_nm]])),
                     info = paste(tstsetup, vsel_nm, sep = "__"))
      )
    }
  }
})

test_that("`cvfun` included in the `refmodel` object works", {
  skip_if_not(run_cvvs)
  tstsetups <- c(
    kept_tst("cvvs",
             grep("^rstanarm\\..*\\.kfold", names(args_cvvs), value = TRUE), 1),
    kept_tst("cvvs",
             grep("^brms\\..*\\.kfold", names(args_cvvs), value = TRUE), 1)
  )
  for (tstsetup in tstsetups) {
    cvvs_cvfun <- do.call(cv_varsel, c(
      list(object = get_ref(args_cvvs[[tstsetup]]$tstsetup_ref), K = K_tst),
      excl_nonargs(args_cvvs[[tstsetup]])
    ))
    vsel_tester(
      cvvs_cvfun,
      with_cv = TRUE,
      refmod_expected = get_ref(args_cvvs[[tstsetup]]$tstsetup_ref),
      cvfits_expected = NULL,
      prd_trms_len_expected = args_cvvs[[tstsetup]]$nterms_max,
      method_expected = args_cvvs[[tstsetup]]$method %||% "forward",
      cv_method_expected = "kfold",
      valsearch_expected = args_cvvs[[tstsetup]]$validate_search,
      search_terms_expected = args_cvvs[[tstsetup]]$search_terms,
      search_trms_empty_size =
        length(args_cvvs[[tstsetup]]$search_terms) &&
        all(grepl("\\+", args_cvvs[[tstsetup]]$search_terms)),
      search_control_expected = args_cvvs[[tstsetup]][c("avoid.increase")],
      info_str = tstsetup
    )
  }
})

## cv_varsel.vsel() -------------------------------------------------------

test_that(paste(
  "cv_varsel.vsel() (in particular, re-using `cv_method` and",
  "`validate_search`) works for `vsel` objects from cv_varsel()"
), {
  skip_if_not(run_cvvs)
  tstsetups <- names(args_cvvs)
  if (!run_more) {
    tstsetups <- kept_tst("cvvs", tstsetups, 2)
  }
  for (tstsetup in kept_tst("cvvs", tstsetups)) {
    refit_prj_crr <- !identical(args_cvvs[[tstsetup]]$validate_search, FALSE) ||
      identical(args_cvvs[[tstsetup]]$cv_method, "kfold")
    nclusters_pred_crr <- nclusters_pred_tst - if (refit_prj_crr) 1L else 0L
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    cvvs_eval <- suppressWarnings(cv_varsel(
      get_cvvs(tstsetup),
      refit_prj = refit_prj_crr, nclusters_pred = nclusters_pred_crr,
      verbose = FALSE, seed = seed2_tst
    ))
    tstsetup_ref <- args_cvvs[[tstsetup]]$tstsetup_ref
    meth_exp_crr <- args_cvvs[[tstsetup]]$method %||% "forward"
    vsel_tester(
      cvvs_eval,
      with_cv = TRUE,
      refmod_expected = get_ref(tstsetup_ref),
      cvfits_expected = if (identical(args_cvvs[[tstsetup]]$cv_method,
                                      "kfold")) {
        get_cvfits(tstsetup_ref)
      } else {
        get_ref(tstsetup_ref)$cvfits
      },
      prd_trms_len_expected = args_cvvs[[tstsetup]]$nterms_max,
      method_expected = meth_exp_crr,
      cv_method_expected = args_cvvs[[tstsetup]]$cv_method,
      nloo_expected = args_cvvs[[tstsetup]]$nloo,
      valsearch_expected = args_cvvs[[tstsetup]]$validate_search,
      refit_prj_expected = refit_prj_crr,
      nprjdraws_eval_expected = if (!refit_prj_crr && meth_exp_crr == "L1") {
        1L
      } else if (!refit_prj_crr) {
        nclusters_tst
      } else {
        nclusters_pred_crr
      },
      search_terms_expected = args_cvvs[[tstsetup]]$search_terms,
      search_trms_empty_size =
        length(args_cvvs[[tstsetup]]$search_terms) &&
        all(grepl("\\+", args_cvvs[[tstsetup]]$search_terms)),
      search_control_expected = args_cvvs[[tstsetup]][c("avoid.increase")],
      info_str = tstsetup
    )
  }
})

test_that(paste(
  "cv_varsel.vsel() with PSIS-LOO CV and `validate_search = FALSE` works for",
  "`vsel` objects from varsel()"
), {
  skip_if_not(run_vs)
  skip_if_not(run_cvvs)
  tstsetup_counter <- 0L
  for (tstsetup in kept_tst("vs", names(args_vs))) {
    if (!run_more && tstsetup_counter > 0L) {
      next
    } else if (run_more && tstsetup_counter > 0L) {
      refit_prj_crr <- TRUE
      nclusters_pred_crr <- args_vs[[tstsetup]]$nclusters_pred - 1L
    } else {
      refit_prj_crr <- FALSE
      nclusters_pred_crr <- args_vs[[tstsetup]]$nclusters_pred
    }
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    cvvs_eval <- suppressWarnings(cv_varsel(
      get_vs(tstsetup), validate_search = FALSE, refit_prj = refit_prj_crr,
      nclusters_pred = nclusters_pred_crr, verbose = FALSE, seed = seed2_tst
    ))
    tstsetup_ref <- args_vs[[tstsetup]]$tstsetup_ref
    meth_exp_crr <- args_vs[[tstsetup]]$method %||% "forward"
    vsel_tester(
      cvvs_eval,
      with_cv = TRUE,
      refmod_expected = get_ref(tstsetup_ref),
      prd_trms_len_expected = args_vs[[tstsetup]]$nterms_max,
      method_expected = meth_exp_crr,
      cv_method_expected = "LOO",
      valsearch_expected = FALSE,
      refit_prj_expected = refit_prj_crr,
      nprjdraws_eval_expected = if (!refit_prj_crr && meth_exp_crr == "L1") {
        1L
      } else if (!refit_prj_crr) {
        nclusters_tst
      } else {
        nclusters_pred_crr
      },
      search_terms_expected = args_vs[[tstsetup]]$search_terms,
      search_trms_empty_size =
        length(args_vs[[tstsetup]]$search_terms) &&
        all(grepl("\\+", args_vs[[tstsetup]]$search_terms)),
      search_control_expected = args_vs[[tstsetup]][c("avoid.increase")],
      info_str = tstsetup
    )
    tstsetup_counter <- tstsetup_counter + 1L
  }
})

test_that(paste(
  "cv_varsel.vsel() with K-fold CV and `validate_search = FALSE` works for",
  "`vsel` objects from varsel()"
), {
  skip_if_not(run_vs)
  skip_if_not(run_cvvs)
  tstsetup_counter <- 0L
  for (tstsetup in kept_tst("vs", names(args_vs))) {
    tstsetup_ref <- args_vs[[tstsetup]]$tstsetup_ref
    if (grepl("\\.with_wobs", tstsetup_ref) &&
        args_vs[[tstsetup]]$pkg_nm == "rstanarm") {
      # Currently, rstanarm:::kfold.stanreg() doesn't support observation
      # weights:
      next
    } else if (args_vs[[tstsetup]]$fam_nm == "cumul" &&
               args_vs[[tstsetup]]$pkg_nm == "rstanarm") {
      # Currently, rstanarm:::kfold.stanreg() doesn't work for
      # rstanarm::stan_polr() fits, see rstanarm issue stan-dev/rstanarm#564:
      next
    } else if (!tstsetup_ref %in% tstsetups_ref_kfold) {
      # We would need to call run_cvfun() for this reference model object:
      next
    }
    if (!run_more && tstsetup_counter > 0L) {
      next
    } else if (run_more && tstsetup_counter > 0L) {
      nclusters_pred_crr <- args_vs[[tstsetup]]$nclusters_pred - 1L
    } else {
      nclusters_pred_crr <- args_vs[[tstsetup]]$nclusters_pred
    }
    if (is_dropped_tst("cvfits", tstsetup_ref)) {
      # The K-fold fits of this reference model are dropped:
      next
    }
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    cvvs_eval <- suppressWarnings(cv_varsel(
      get_vs(tstsetup), cv_method = "kfold", cvfits = get_cvfits(tstsetup_ref),
      validate_search = FALSE, nclusters_pred = nclusters_pred_crr,
      verbose = FALSE, seed = seed2_tst
    ))
    meth_exp_crr <- args_vs[[tstsetup]]$method %||% "forward"
    vsel_tester(
      cvvs_eval,
      with_cv = TRUE,
      refmod_expected = get_ref(tstsetup_ref),
      cvfits_expected = get_cvfits(tstsetup_ref),
      prd_trms_len_expected = args_vs[[tstsetup]]$nterms_max,
      method_expected = meth_exp_crr,
      cv_method_expected = "kfold",
      nloo_expected = NULL,
      valsearch_expected = FALSE,
      nprjdraws_eval_expected = nclusters_pred_crr,
      search_terms_expected = args_vs[[tstsetup]]$search_terms,
      search_trms_empty_size =
        length(args_vs[[tstsetup]]$search_terms) &&
        all(grepl("\\+", args_vs[[tstsetup]]$search_terms)),
      search_control_expected = args_vs[[tstsetup]][c("avoid.increase")],
      info_str = tstsetup
    )
    tstsetup_counter <- tstsetup_counter + 1L
  }
})

test_that(paste(
  "cv_varsel.vsel() with PSIS-LOO CV and `validate_search = FALSE` works for",
  "`vsel` objects from cv_varsel() created with `validate_search = TRUE`"
), {
  skip_if_not(run_cvvs)
  tstsetups <- names(args_cvvs)
  if (!run_more) {
    tstsetups <- kept_tst("cvvs", tstsetups, 1)
  }
  for (tstsetup in kept_tst("cvvs", tstsetups)) {
    if (isFALSE(args_cvvs[[tstsetup]]$validate_search)) {
      next
    }
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    if (identical(args_cvvs[[tstsetup]]$cv_method, "kfold")) {
      cvvs_eval <- suppressWarnings(cv_varsel(
        get_cvvs(tstsetup), cv_method = "LOO", validate_search = FALSE,
        refit_prj = FALSE, verbose = FALSE, seed = seed2_tst
      ))
    } else {
      cvvs_eval <- suppressWarnings(cv_varsel(
        get_cvvs(tstsetup), nloo = nobsv, validate_search = FALSE,
        refit_prj = FALSE, verbose = FALSE, seed = seed2_tst
      ))
    }
    tstsetup_ref <- args_cvvs[[tstsetup]]$tstsetup_ref
    meth_exp_crr <- args_cvvs[[tstsetup]]$method %||% "forward"
    extra_tol_crr <- 1.1
    if (meth_exp_crr == "L1" &&
        any(grepl(":", ranking(cvvs_eval)[["fulldata"]]))) {
      ### Testing for non-increasing element `ce` (for increasing model size)
      ### doesn't make sense if the ranking of predictors involved in
      ### interactions has been changed, so we choose a higher `extra_tol`:
      extra_tol_crr <- 1.2
      ###
    }
    vsel_tester(
      cvvs_eval,
      with_cv = TRUE,
      refmod_expected = get_ref(tstsetup_ref),
      cvfits_expected = if (identical(args_cvvs[[tstsetup]]$cv_method,
                                      "kfold")) {
        get_cvfits(tstsetup_ref)
      } else {
        get_ref(tstsetup_ref)$cvfits
      },
      prd_trms_len_expected = args_cvvs[[tstsetup]]$nterms_max,
      method_expected = meth_exp_crr,
      cv_method_expected = "LOO",
      valsearch_expected = FALSE,
      refit_prj_expected = FALSE,
      K_expected = if (identical(args_cvvs[[tstsetup]]$cv_method, "kfold")) {
        K_tst
      } else {
        NULL
      },
      search_terms_expected = args_cvvs[[tstsetup]]$search_terms,
      search_trms_empty_size =
        length(args_cvvs[[tstsetup]]$search_terms) &&
        all(grepl("\\+", args_cvvs[[tstsetup]]$search_terms)),
      search_control_expected = args_cvvs[[tstsetup]][c("avoid.increase")],
      extra_tol = extra_tol_crr,
      info_str = tstsetup
    )
  }
})

test_that(paste(
  "cv_varsel.vsel() with K-fold CV and `validate_search = FALSE` works for",
  "`vsel` objects from cv_varsel() created with `validate_search = TRUE`"
), {
  skip_if_not(run_cvvs)
  tstsetups <- names(args_cvvs)
  if (!run_more) {
    tstsetups <- kept_tst("cvvs", tstsetups, 11)
  }
  for (tstsetup in kept_tst("cvvs", tstsetups)) {
    tstsetup_ref <- args_cvvs[[tstsetup]]$tstsetup_ref
    if (isFALSE(args_cvvs[[tstsetup]]$validate_search)) {
      next
    } else if (grepl("\\.with_wobs", tstsetup_ref) &&
               args_cvvs[[tstsetup]]$pkg_nm == "rstanarm") {
      # Currently, rstanarm:::kfold.stanreg() doesn't support observation
      # weights:
      next
    } else if (args_cvvs[[tstsetup]]$fam_nm == "cumul" &&
               args_cvvs[[tstsetup]]$pkg_nm == "rstanarm") {
      # Currently, rstanarm:::kfold.stanreg() doesn't work for
      # rstanarm::stan_polr() fits, see rstanarm issue stan-dev/rstanarm#564:
      next
    }
    nclusters_pred_crr <- args_cvvs[[tstsetup]]$nclusters_pred - 1L
    if (tstsetup_ref %in% tstsetups_ref_kfold &&
        is_dropped_tst("cvfits", tstsetup_ref)) {
      # The K-fold fits of this reference model are dropped:
      next
    }
    # `NULL` (cv_varsel() then runs the K-fold refits itself) if the setup
    # has no K-fold fits for this reference model:
    cvfits_crr <- if (tstsetup_ref %in% tstsetups_ref_kfold) {
      get_cvfits(tstsetup_ref)
    }
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    if (identical(args_cvvs[[tstsetup]]$cv_method, "kfold")) {
      cvvs_eval <- suppressWarnings(cv_varsel(
        get_cvvs(tstsetup), validate_search = FALSE,
        nclusters_pred = nclusters_pred_crr, verbose = FALSE, seed = seed2_tst
      ))
    } else {
      cvvs_eval <- suppressWarnings(cv_varsel(
        get_cvvs(tstsetup), cv_method = "kfold", K = K_tst,
        cvfits = cvfits_crr, validate_search = FALSE,
        nclusters_pred = nclusters_pred_crr, verbose = FALSE, seed = seed2_tst
      ))
    }
    meth_exp_crr <- args_cvvs[[tstsetup]]$method %||% "forward"
    vsel_tester(
      cvvs_eval,
      with_cv = TRUE,
      refmod_expected = get_ref(tstsetup_ref),
      cvfits_expected = cvfits_crr,
      prd_trms_len_expected = args_cvvs[[tstsetup]]$nterms_max,
      method_expected = meth_exp_crr,
      cv_method_expected = "kfold",
      valsearch_expected = FALSE,
      nprjdraws_eval_expected = nclusters_pred_crr,
      search_terms_expected = args_cvvs[[tstsetup]]$search_terms,
      search_trms_empty_size =
        length(args_cvvs[[tstsetup]]$search_terms) &&
        all(grepl("\\+", args_cvvs[[tstsetup]]$search_terms)),
      search_control_expected = args_cvvs[[tstsetup]][c("avoid.increase")],
      info_str = tstsetup
    )
  }
})

test_that(paste(
  "switching the CV method in cv_varsel.vsel() works for `vsel` objects from",
  "cv_varsel() created with `validate_search = FALSE`"
), {
  skip_if_not(run_cvvs)
  tstsetups <- names(args_cvvs)
  if (!run_more) {
    tstsetups <- kept_tst("cvvs", tstsetups, 3)
  }
  for (tstsetup in kept_tst("cvvs", tstsetups)) {
    tstsetup_ref <- args_cvvs[[tstsetup]]$tstsetup_ref
    if (!isFALSE(args_cvvs[[tstsetup]]$validate_search)) {
      next
    } else if (grepl("\\.with_wobs", tstsetup_ref) &&
               args_cvvs[[tstsetup]]$pkg_nm == "rstanarm") {
      # Currently, rstanarm:::kfold.stanreg() doesn't support observation
      # weights:
      next
    } else if (args_cvvs[[tstsetup]]$fam_nm == "cumul" &&
               args_cvvs[[tstsetup]]$pkg_nm == "rstanarm") {
      # Currently, rstanarm:::kfold.stanreg() doesn't work for
      # rstanarm::stan_polr() fits, see rstanarm issue stan-dev/rstanarm#564:
      next
    }
    nclusters_pred_crr <- args_cvvs[[tstsetup]]$nclusters_pred - 1L
    if (tstsetup_ref %in% tstsetups_ref_kfold &&
        is_dropped_tst("cvfits", tstsetup_ref)) {
      # The K-fold fits of this reference model are dropped:
      next
    }
    # `NULL` (cv_varsel() then runs the K-fold refits itself) if the setup
    # has no K-fold fits for this reference model:
    cvfits_crr <- if (tstsetup_ref %in% tstsetups_ref_kfold) {
      get_cvfits(tstsetup_ref)
    }
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    if (identical(args_cvvs[[tstsetup]]$cv_method, "kfold")) {
      cv_meth_crr <- "LOO"
      cvvs_eval <- suppressWarnings(cv_varsel(
        get_cvvs(tstsetup), cv_method = cv_meth_crr,
        nclusters_pred = nclusters_pred_crr, verbose = FALSE, seed = seed2_tst
      ))
    } else {
      cv_meth_crr <- "kfold"
      cvvs_eval <- suppressWarnings(cv_varsel(
        get_cvvs(tstsetup), cv_method = cv_meth_crr, K = K_tst,
        cvfits = cvfits_crr, nclusters_pred = nclusters_pred_crr,
        verbose = FALSE, seed = seed2_tst
      ))
    }
    meth_exp_crr <- args_cvvs[[tstsetup]]$method %||% "forward"
    vsel_tester(
      cvvs_eval,
      with_cv = TRUE,
      refmod_expected = get_ref(tstsetup_ref),
      cvfits_expected = cvfits_crr,
      prd_trms_len_expected = args_cvvs[[tstsetup]]$nterms_max,
      method_expected = meth_exp_crr,
      cv_method_expected = cv_meth_crr,
      valsearch_expected = FALSE,
      K_expected = K_tst,
      nprjdraws_eval_expected = nclusters_pred_crr,
      search_terms_expected = args_cvvs[[tstsetup]]$search_terms,
      search_trms_empty_size =
        length(args_cvvs[[tstsetup]]$search_terms) &&
        all(grepl("\\+", args_cvvs[[tstsetup]]$search_terms)),
      search_control_expected = args_cvvs[[tstsetup]][c("avoid.increase")],
      info_str = tstsetup
    )
  }
})

test_that(paste(
  "switching the CV method in cv_varsel.vsel() works for `vsel` objects from",
  "cv_varsel() created with `validate_search = TRUE`"
), {
  skip_if_not(run_cvvs)
  tstsetups <- names(args_cvvs)
  if (!run_more) {
    tstsetups <- kept_tst("cvvs", tstsetups, 11)
  }
  for (tstsetup in kept_tst("cvvs", tstsetups)) {
    tstsetup_ref <- args_cvvs[[tstsetup]]$tstsetup_ref
    if (isFALSE(args_cvvs[[tstsetup]]$validate_search)) {
      next
    } else if (grepl("\\.with_wobs", tstsetup_ref) &&
               args_cvvs[[tstsetup]]$pkg_nm == "rstanarm") {
      # Currently, rstanarm:::kfold.stanreg() doesn't support observation
      # weights:
      next
    } else if (args_cvvs[[tstsetup]]$fam_nm == "cumul" &&
               args_cvvs[[tstsetup]]$pkg_nm == "rstanarm") {
      # Currently, rstanarm:::kfold.stanreg() doesn't work for
      # rstanarm::stan_polr() fits, see rstanarm issue stan-dev/rstanarm#564:
      next
    }
    nclusters_pred_crr <- args_cvvs[[tstsetup]]$nclusters_pred - 1L
    if (tstsetup_ref %in% tstsetups_ref_kfold &&
        is_dropped_tst("cvfits", tstsetup_ref)) {
      # The K-fold fits of this reference model are dropped:
      next
    }
    # `NULL` (cv_varsel() then runs the K-fold refits itself) if the setup
    # has no K-fold fits for this reference model:
    cvfits_crr <- if (tstsetup_ref %in% tstsetups_ref_kfold) {
      get_cvfits(tstsetup_ref)
    }
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    if (identical(args_cvvs[[tstsetup]]$cv_method, "kfold")) {
      cv_meth_crr <- "LOO"
      nloo_crr <- nloo_tst[["subsmpl"]][["nloo"]]
      cvvs_eval <- suppressWarnings(cv_varsel(
        get_cvvs(tstsetup), cv_method = cv_meth_crr, nloo = nloo_crr,
        nclusters_pred = nclusters_pred_crr, verbose = FALSE, seed = seed2_tst
      ))
    } else {
      cv_meth_crr <- "kfold"
      nloo_crr <- NULL
      cvvs_eval <- suppressWarnings(cv_varsel(
        get_cvvs(tstsetup), cv_method = cv_meth_crr, K = K_tst,
        cvfits = cvfits_crr, nclusters_pred = nclusters_pred_crr,
        verbose = FALSE, seed = seed2_tst
      ))
    }
    meth_exp_crr <- args_cvvs[[tstsetup]]$method %||% "forward"
    vsel_tester(
      cvvs_eval,
      with_cv = TRUE,
      refmod_expected = get_ref(tstsetup_ref),
      cvfits_expected = cvfits_crr,
      prd_trms_len_expected = args_cvvs[[tstsetup]]$nterms_max,
      method_expected = meth_exp_crr,
      cv_method_expected = cv_meth_crr,
      nloo_expected = nloo_crr,
      valsearch_expected = TRUE,
      K_expected = K_tst,
      nprjdraws_eval_expected = nclusters_pred_crr,
      search_terms_expected = args_cvvs[[tstsetup]]$search_terms,
      search_trms_empty_size =
        length(args_cvvs[[tstsetup]]$search_terms) &&
        all(grepl("\\+", args_cvvs[[tstsetup]]$search_terms)),
      search_control_expected = args_cvvs[[tstsetup]][c("avoid.increase")],
      info_str = tstsetup
    )
  }
})

test_that(paste(
  "cv_varsel.vsel() with PSIS-LOO CV and `validate_search = TRUE` works for",
  "`vsel` objects from varsel()"
), {
  skip_if_not(run_vs)
  skip_if_not(run_cvvs)
  tstsetup_counter <- 0L
  for (tstsetup in kept_tst("vs", names(args_vs))) {
    if ((!run_more && tstsetup_counter > 0L) ||
        (run_more && !args_vs[[tstsetup]]$mod_nm %in% c("glm", "gam"))) {
      next
    } else if (run_more && tstsetup_counter > 0L) {
      nclusters_pred_crr <- args_vs[[tstsetup]]$nclusters_pred - 1L
    } else {
      nclusters_pred_crr <- args_vs[[tstsetup]]$nclusters_pred
    }
    nloo_crr <- nloo_tst[["subsmpl"]][["nloo"]]
    # Get the objects outside of try(), which would also catch a failed
    # build:
    vs_crr <- get_vs(tstsetup)
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    cvvs_eval <- try(
      suppressWarnings(cv_varsel(
        vs_crr, nloo = nloo_crr, nclusters_pred = nclusters_pred_crr,
        verbose = FALSE, seed = seed2_tst
      )),
      silent = TRUE
    )
    if (inherits(cvvs_eval, "try-error")) {
      message("Failure for `tstsetup = \"", tstsetup, "\"` in a cv_varsel.vsel() ",
              "test. Error message: \"",
              attr(cvvs_eval, "condition")$message, "\"")
      # Check that this is a "pwrssUpdate" failure in lme4, so for solving this,
      # we would either need to tweak the lme4 tuning parameters manually (via
      # `...`) or change the data-generating mechanism here in the tests (to
      # obtain less extreme or more data):
      expect_true(grepl("pwrssUpdate", attr(cvvs_eval, "condition")$message),
                  info = tstsetup)
      # Furthermore, this should only occur in the `run_more = TRUE` case, so it
      # can be skipped (because there are enough other `tstsetups` for which
      # this works):
      expect_true(run_more, info = tstsetup)
      next
    }
    tstsetup_ref <- args_vs[[tstsetup]]$tstsetup_ref
    meth_exp_crr <- args_vs[[tstsetup]]$method %||% "forward"
    vsel_tester(
      cvvs_eval,
      with_cv = TRUE,
      refmod_expected = get_ref(tstsetup_ref),
      prd_trms_len_expected = args_vs[[tstsetup]]$nterms_max,
      method_expected = meth_exp_crr,
      cv_method_expected = "LOO",
      nloo_expected = nloo_crr,
      valsearch_expected = TRUE,
      nprjdraws_eval_expected = nclusters_pred_crr,
      search_terms_expected = args_vs[[tstsetup]]$search_terms,
      search_trms_empty_size =
        length(args_vs[[tstsetup]]$search_terms) &&
        all(grepl("\\+", args_vs[[tstsetup]]$search_terms)),
      search_control_expected = args_vs[[tstsetup]][c("avoid.increase")],
      info_str = tstsetup
    )
    tstsetup_counter <- tstsetup_counter + 1L
  }
})

test_that(paste(
  "cv_varsel.vsel() with K-fold CV and `validate_search = TRUE` works for",
  "`vsel` objects from varsel()"
), {
  skip_if_not(run_vs)
  skip_if_not(run_cvvs)
  tstsetup_counter <- 0L
  for (tstsetup in kept_tst("vs", names(args_vs))) {
    tstsetup_ref <- args_vs[[tstsetup]]$tstsetup_ref
    if (grepl("\\.with_wobs", tstsetup_ref) &&
        args_vs[[tstsetup]]$pkg_nm == "rstanarm") {
      # Currently, rstanarm:::kfold.stanreg() doesn't support observation
      # weights:
      next
    } else if (args_vs[[tstsetup]]$fam_nm == "cumul" &&
               args_vs[[tstsetup]]$pkg_nm == "rstanarm") {
      # Currently, rstanarm:::kfold.stanreg() doesn't work for
      # rstanarm::stan_polr() fits, see rstanarm issue stan-dev/rstanarm#564:
      next
    } else if (!tstsetup_ref %in% tstsetups_ref_kfold) {
      # We would need to call run_cvfun() for this reference model object:
      next
    }
    if (!run_more && tstsetup_counter > 0L) {
      next
    } else if (run_more && tstsetup_counter > 0L) {
      nclusters_pred_crr <- args_vs[[tstsetup]]$nclusters_pred - 1L
    } else {
      nclusters_pred_crr <- args_vs[[tstsetup]]$nclusters_pred
    }
    if (is_dropped_tst("cvfits", tstsetup_ref)) {
      # The K-fold fits of this reference model are dropped:
      next
    }
    # Get the objects outside of try(), which would also catch a failed
    # build:
    vs_crr <- get_vs(tstsetup)
    cvfits_crr <- get_cvfits(tstsetup_ref)
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    cvvs_eval <- try(
      suppressWarnings(cv_varsel(
        vs_crr, cv_method = "kfold",
        cvfits = cvfits_crr,
        nclusters_pred = nclusters_pred_crr, verbose = FALSE, seed = seed2_tst
      )),
      silent = TRUE
    )
    if (inherits(cvvs_eval, "try-error")) {
      message("Failure for `tstsetup = \"", tstsetup, "\"` in a cv_varsel.vsel() ",
              "test. Error message: \"",
              attr(cvvs_eval, "condition")$message, "\"")
      # Check that this is a "pwrssUpdate" failure in lme4, so for solving this,
      # we would either need to tweak the lme4 tuning parameters manually (via
      # `...`) or change the data-generating mechanism here in the tests (to
      # obtain less extreme or more data):
      expect_true(grepl("pwrssUpdate", attr(cvvs_eval, "condition")$message),
                  info = tstsetup)
      # Furthermore, this should only occur in the `run_more = TRUE` case, so it
      # can be skipped (because there are enough other `tstsetups` for which
      # this works):
      expect_true(run_more, info = tstsetup)
      next
    }
    meth_exp_crr <- args_vs[[tstsetup]]$method %||% "forward"
    vsel_tester(
      cvvs_eval,
      with_cv = TRUE,
      refmod_expected = get_ref(tstsetup_ref),
      cvfits_expected = cvfits_crr,
      prd_trms_len_expected = args_vs[[tstsetup]]$nterms_max,
      method_expected = meth_exp_crr,
      cv_method_expected = "kfold",
      valsearch_expected = TRUE,
      nprjdraws_eval_expected = nclusters_pred_crr,
      search_terms_expected = args_vs[[tstsetup]]$search_terms,
      search_trms_empty_size =
        length(args_vs[[tstsetup]]$search_terms) &&
        all(grepl("\\+", args_vs[[tstsetup]]$search_terms)),
      search_control_expected = args_vs[[tstsetup]][c("avoid.increase")],
      info_str = tstsetup
    )
    tstsetup_counter <- tstsetup_counter + 1L
  }
})

test_that(paste(
  "cv_varsel.vsel() with PSIS-LOO CV and `validate_search = TRUE` works for",
  "`vsel` objects from cv_varsel() created with `validate_search = FALSE`"
), {
  skip_if_not(run_cvvs)
  tstsetups <- names(args_cvvs)
  if (!run_more) {
    tstsetups <- kept_tst("cvvs", tstsetups, 3)
  }
  for (tstsetup in kept_tst("cvvs", tstsetups)) {
    if (run_more && !args_cvvs[[tstsetup]]$mod_nm %in% c("glm", "gam")) {
      # Save some time:
      next
    }
    if (!isFALSE(args_cvvs[[tstsetup]]$validate_search)) {
      next
    }
    nclusters_pred_crr <- args_cvvs[[tstsetup]]$nclusters_pred - 1L
    # Get the objects outside of try(), which would also catch a failed
    # build:
    cvvs_crr <- get_cvvs(tstsetup)
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    if (identical(args_cvvs[[tstsetup]]$cv_method, "kfold")) {
      nloo_crr <- nloo_tst[["subsmpl"]][["nloo"]]
      cvvs_eval <- try(
        suppressWarnings(cv_varsel(
          cvvs_crr, cv_method = "LOO", nloo = nloo_crr,
          validate_search = TRUE, nclusters_pred = nclusters_pred_crr,
          verbose = FALSE, seed = seed2_tst
        )),
        silent = TRUE
      )
    } else {
      nloo_crr <- cvvs_crr[["nloo"]]
      cvvs_eval <- try(
        suppressWarnings(cv_varsel(
          cvvs_crr, validate_search = TRUE,
          nclusters_pred = nclusters_pred_crr, verbose = FALSE, seed = seed2_tst
        )),
        silent = TRUE
      )
    }
    if (inherits(cvvs_eval, "try-error")) {
      message("Failure for `tstsetup = \"", tstsetup, "\"` in a cv_varsel.vsel() ",
              "test. Error message: \"",
              attr(cvvs_eval, "condition")$message, "\"")
      # Check that this is a "pwrssUpdate" failure in lme4, so for solving this,
      # we would either need to tweak the lme4 tuning parameters manually (via
      # `...`) or change the data-generating mechanism here in the tests (to
      # obtain less extreme or more data):
      expect_true(grepl("pwrssUpdate", attr(cvvs_eval, "condition")$message),
                  info = tstsetup)
      # Furthermore, this should only occur in the `run_more = TRUE` case, so it
      # can be skipped (because there are enough other `tstsetups` for which
      # this works):
      expect_true(run_more, info = tstsetup)
      next
    }
    tstsetup_ref <- args_cvvs[[tstsetup]]$tstsetup_ref
    meth_exp_crr <- args_cvvs[[tstsetup]]$method %||% "forward"
    extra_tol_crr <- 1.1
    if (meth_exp_crr == "L1" &&
        any(grepl(":", ranking(cvvs_eval)[["fulldata"]]))) {
      ### Testing for non-increasing element `ce` (for increasing model size)
      ### doesn't make sense if the ranking of predictors involved in
      ### interactions has been changed, so we choose a higher `extra_tol`:
      extra_tol_crr <- 1.2
      ###
    }
    vsel_tester(
      cvvs_eval,
      with_cv = TRUE,
      refmod_expected = get_ref(tstsetup_ref),
      cvfits_expected = if (identical(args_cvvs[[tstsetup]]$cv_method,
                                      "kfold")) {
        get_cvfits(tstsetup_ref)
      } else {
        get_ref(tstsetup_ref)$cvfits
      },
      prd_trms_len_expected = args_cvvs[[tstsetup]]$nterms_max,
      method_expected = meth_exp_crr,
      cv_method_expected = "LOO",
      nloo_expected = nloo_crr,
      valsearch_expected = TRUE,
      nprjdraws_eval_expected = nclusters_pred_crr,
      K_expected = if (identical(args_cvvs[[tstsetup]]$cv_method, "kfold")) {
        K_tst
      } else {
        NULL
      },
      search_terms_expected = args_cvvs[[tstsetup]]$search_terms,
      search_trms_empty_size =
        length(args_cvvs[[tstsetup]]$search_terms) &&
        all(grepl("\\+", args_cvvs[[tstsetup]]$search_terms)),
      search_control_expected = args_cvvs[[tstsetup]][c("avoid.increase")],
      extra_tol = extra_tol_crr,
      info_str = tstsetup
    )
  }
})

test_that(paste(
  "cv_varsel.vsel() with K-fold CV and `validate_search = TRUE` works for",
  "`vsel` objects from cv_varsel() created with `validate_search = FALSE`"
), {
  skip_if_not(run_cvvs)
  tstsetups <- names(args_cvvs)
  if (!run_more) {
    tstsetups <- kept_tst("cvvs", tstsetups, 3)
  }
  for (tstsetup in kept_tst("cvvs", tstsetups)) {
    tstsetup_ref <- args_cvvs[[tstsetup]]$tstsetup_ref
    if (!isFALSE(args_cvvs[[tstsetup]]$validate_search)) {
      next
    } else if (grepl("\\.with_wobs", tstsetup_ref) &&
               args_cvvs[[tstsetup]]$pkg_nm == "rstanarm") {
      # Currently, rstanarm:::kfold.stanreg() doesn't support observation
      # weights:
      next
    } else if (args_cvvs[[tstsetup]]$fam_nm == "cumul" &&
               args_cvvs[[tstsetup]]$pkg_nm == "rstanarm") {
      # Currently, rstanarm:::kfold.stanreg() doesn't work for
      # rstanarm::stan_polr() fits, see rstanarm issue stan-dev/rstanarm#564:
      next
    }
    nclusters_pred_crr <- args_cvvs[[tstsetup]]$nclusters_pred - 1L
    if (tstsetup_ref %in% tstsetups_ref_kfold &&
        is_dropped_tst("cvfits", tstsetup_ref)) {
      # The K-fold fits of this reference model are dropped:
      next
    }
    # `NULL` (cv_varsel() then runs the K-fold refits itself) if the setup
    # has no K-fold fits for this reference model:
    cvfits_crr <- if (tstsetup_ref %in% tstsetups_ref_kfold) {
      get_cvfits(tstsetup_ref)
    }
    # Get the objects outside of try(), which would also catch a failed
    # build:
    cvvs_crr <- get_cvvs(tstsetup)
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    if (identical(args_cvvs[[tstsetup]]$cv_method, "kfold")) {
      cvvs_eval <- try(
        suppressWarnings(cv_varsel(
          cvvs_crr, validate_search = TRUE,
          nclusters_pred = nclusters_pred_crr, verbose = FALSE, seed = seed2_tst
        )),
        silent = TRUE
      )
    } else {
      cvvs_eval <- try(
        suppressWarnings(cv_varsel(
          cvvs_crr, cv_method = "kfold", K = K_tst,
          cvfits = cvfits_crr, validate_search = TRUE,
          nclusters_pred = nclusters_pred_crr, verbose = FALSE, seed = seed2_tst
        )),
        silent = TRUE
      )
    }
    if (inherits(cvvs_eval, "try-error")) {
      message("Failure for `tstsetup = \"", tstsetup, "\"` in a cv_varsel.vsel() ",
              "test. Error message: \"",
              attr(cvvs_eval, "condition")$message, "\"")
      # Check that this is a "pwrssUpdate" failure in lme4, so for solving this,
      # we would either need to tweak the lme4 tuning parameters manually (via
      # `...`) or change the data-generating mechanism here in the tests (to
      # obtain less extreme or more data):
      expect_true(grepl("pwrssUpdate", attr(cvvs_eval, "condition")$message),
                  info = tstsetup)
      # Furthermore, this should only occur in the `run_more = TRUE` case, so it
      # can be skipped (because there are enough other `tstsetups` for which
      # this works):
      expect_true(run_more, info = tstsetup)
      next
    }
    meth_exp_crr <- args_cvvs[[tstsetup]]$method %||% "forward"
    vsel_tester(
      cvvs_eval,
      with_cv = TRUE,
      refmod_expected = get_ref(tstsetup_ref),
      cvfits_expected = cvfits_crr,
      prd_trms_len_expected = args_cvvs[[tstsetup]]$nterms_max,
      method_expected = meth_exp_crr,
      cv_method_expected = "kfold",
      valsearch_expected = TRUE,
      nprjdraws_eval_expected = nclusters_pred_crr,
      search_terms_expected = args_cvvs[[tstsetup]]$search_terms,
      search_trms_empty_size =
        length(args_cvvs[[tstsetup]]$search_terms) &&
        all(grepl("\\+", args_cvvs[[tstsetup]]$search_terms)),
      search_control_expected = args_cvvs[[tstsetup]][c("avoid.increase")],
      info_str = tstsetup
    )
  }
})

# run_cvfun() -------------------------------------------------------------

test_that("argument `folds` of run_cvfun() works", {
  skip_if_not(run_cvvs)
  tstsetups <- tstsetups_ref_kfold
  if (!run_more) {
    tstsetups <- kept_tst("cvfits", tstsetups, 1)
  }
  withr::local_preserve_seed()
  for (tstsetup in kept_tst("cvfits", tstsetups)) {
    set.seed(seed3_tst)
    folds_sep <- cv_folds(nobsv, K = K_tst)
    cvfits_sep <- run_cvfun(object = get_ref(tstsetup), folds = folds_sep)
    expect_identical(lapply(cvfits_sep, as.matrix),
                     lapply(get_cvfits(tstsetup), as.matrix), info = tstsetup)
  }
})
