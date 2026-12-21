# Function to project the reference model onto a single submodel with predictor
# terms given in `predictor_terms`. Note that "single submodel" does not refer
# to a single fit (there are as many fits for this single submodel as there are
# projected draws). The case `is.null(search_control)` occurs in two situations:
# (i) when called from search_forward() with `...` as the intended control
# arguments and (ii) when called from perf_eval(). At the end, init_submodl() is
# called, so the output is of class `submodl`.
proj_to_submodl <- function(predictor_terms, p_ref, refmodel,
                            search_control = NULL, verbose, ...) {
  if (n_dpars(refmodel) > 1L) {
    # One latent projection per predicted dpar (see `R/dpars.R`):
    return(proj_to_submodl_dpars(predictor_terms, p_ref = p_ref,
                                 refmodel = refmodel,
                                 search_control = search_control,
                                 verbose = verbose, ...))
  }
  y_unqs_aug <- refmodel$family$cats
  if (refmodel$family$for_latent && !is.null(y_unqs_aug)) {
    y_unqs_aug <- NULL
  }
  terms_ <- unique(unlist(predictor_terms))
  if (!is.null(search_control)) {
    dot_args_divmin <- search_control
  } else {
    dot_args_divmin <- list(...)
  }
  # Fast path for the multi-draw fitters of divmin() (see divmin_multi()): the
  # submodel formula, the draw-wise formulas and the shared model matrix depend
  # only on the reference model and the predictor terms, so proj_cache_store()
  # caches them. The submodel fits are the same as from divmin().
  # The negative binomial projection alternates with the projection of the
  # shapes (see nb_alternate()):
  nb_alt <- nb_alternates(refmodel)
  # With offsets (see proj_offs_fit()), the submodel fits use the offsets, and
  # their response is the reference means with offsets (for the augmented-data
  # projection, the weights). Otherwise, the response is the reference means
  # without offsets:
  offs_fit <- proj_offs_fit(refmodel)
  mu_fit <- if (offs_fit) p_ref$mu_offs else p_ref$mu
  y_fit <- if (is.null(y_unqs_aug)) mu_fit else p_ref$mu
  # divmin_multi() has no sign constraints, so the monotonic projection of mo()
  # terms uses divmin():
  mo_cons <- has_mo_term(terms_) && mo_monotone(refmodel)
  use_fast <- !mo_cons && is.null(y_unqs_aug) && !nb_alt &&
    uses_divmin(refmodel) &&
    proj_fast_ok(dot_args_divmin) &&
    !anyNA(y_fit)
  store <- if (use_fast) proj_cache_store(refmodel) else NULL
  ent <- NULL
  if (!is.null(store)) {
    cache_key <- paste(c(terms_, NCOL(y_fit)), collapse = "\r")
    ent <- proj_cache_get(store, cache_key)
  }
  subset <- NULL
  if (is.null(ent)) {
    prep <- NULL
    if (!is.null(store)) {
      ent_design <- proj_prepare_design(store, refmodel, terms_, y_fit)
      if (!is.null(ent_design)) {
        fml_divmin <- ent_design$fml_divmin
        prep <- ent_design$prep
      }
    }
    if (is.null(prep)) {
      ent_general <- proj_prepare_general(refmodel, terms_, y_fit,
                                          y_unqs = y_unqs_aug,
                                          use_fast = use_fast)
      subset <- ent_general$subset
      fml_divmin <- ent_general$fml_divmin
      prep <- ent_general$prep
    }
    if (!is.null(store)) {
      proj_cache_put(store, cache_key,
                     list(fml_divmin = fml_divmin, prep = prep))
    }
  } else {
    fml_divmin <- ent$fml_divmin
    prep <- ent$prep
  }

  if (verbose >= 2L) {
    rhs_chr <- as.character(fml_divmin)
    if (length(rhs_chr) != 3) {
      rhs_chr <- paste("<EXCEPTION: Unexpected length of the character-coerced",
                       "formula passed to the divergence minimizer.>")
    }
    verb_out("  Projecting onto `~ ", utils::tail(rhs_chr, 1), "`")
  }

  outdmin <- NULL
  if (use_fast && !is.null(prep)) {
    dot_args_multi <- c(list(family = refmodel$family,
                             weights = refmodel$wobs),
                        dot_args_divmin)
    if (offs_fit) {
      dot_args_multi$offset <- refmodel$offset
    }
    outdmin <- divmin_multi(
      prep$formulas, shared_x = prep$shared_x,
      dot_args = dot_args_multi,
      throw_warn_sdivmin = getOption("projpred.warn_proj_drawwise", TRUE),
      do_check_conv = getOption("projpred.check_convergence", TRUE),
      y = unclass(y_fit)
    )
  }
  if (is.null(outdmin)) {
    if (is.null(subset)) {
      subset <- subset_formula_and_data(
        formula = refmodel$formula, terms_ = terms_,
        data = refmodel$fetch_data(), y = y_fit, y_unqs = y_unqs_aug
      )
      subset$data <- set_contrasts(subset$data, refmodel$contrasts)
    }
    projpred_ws_aug <- mu_fit
    if (refmodel$family$for_augdat && any(refmodel$wobs != 1)) {
      # The augmented-data submodel fitters use the probabilities of the
      # response categories as weights and ignore `weights`, so apply the
      # observation weights to these probabilities. The rows of the
      # augmented-rows matrix are the observations within the response
      # categories:
      projpred_ws_aug <- projpred_ws_aug *
        rep(refmodel$wobs,
            times = nrow(projpred_ws_aug) / length(refmodel$wobs))
    }
    args_divmin <- c(list(formula = fml_divmin,
                          data = subset$data,
                          family = refmodel$family,
                          weights = refmodel$wobs,
                          projpred_var = p_ref$var,
                          projpred_ws_aug = projpred_ws_aug,
                          verbose_divmin = verbose >= 3L),
                     dot_args_divmin)
    if (offs_fit) {
      args_divmin$offset <- refmodel$offset
    }
    # The weights of the projected draws (for clustered draws, the cluster
    # weights) for the criteria that the fits on a fixed basis sum over the
    # draws (see draw_wts()):
    if (uses_divmin(refmodel) && !refmodel$family$for_augdat) {
      args_divmin$projpred_wdraws <- p_ref$wdraws_prj
    }
    if (mo_cons) {
      if (refmodel$family$for_augdat || !uses_divmin(refmodel)) {
        stop_mo_unsupported(paste(
          "the augmented-data projection (the latent projection is supported)",
          "and custom divergence minimizers"
        ), call = NULL)
      }
      trms_sub <- extract_terms_response(fml_divmin)
      has_grp <- length(trms_sub$group_terms) > 0
      # (Additive submodels: divmin() uses the fits on the fixed basis or the
      # unconstrained projection, see mo_smooth_fallback().)
      if (length(trms_sub$additive_terms) == 0 &&
          ((has_grp && !mo_lmm_supported(refmodel$family)) ||
           (!has_grp && !identical(getOption("projpred.glm_fitter",
                                             "fit_glm_ridge_callback"),
                                   "fit_glm_ridge_callback")))) {
        stop_mo_unsupported(paste0(
          "other submodel fitters than the default one, and ",
          mo_lmm_unsupported_why()
        ), call = NULL)
      }
      if (length(trms_sub$additive_terms) > 0 &&
          !mo_additive_fixed_ok(fml_divmin, args_divmin, has_grp)) {
        # No constrained fit on a fixed basis for this additive submodel (for
        # example for another family): the unconstrained projection, without
        # the projection onto the full model (see mo_smooth_fallback()):
        mo_smooth_fallback(fml_divmin)
      } else {
        # The signs of the mo() terms in the projection onto the full model,
        # for the monotonicity constraint:
        args_divmin$projpred_mo_signs <- mo_full_signs(p_ref, refmodel,
                                                       args_divmin)
      }
    }
    if (nb_alt) {
      outdmin <- nb_alternate(args_divmin, p_ref = p_ref, refmodel = refmodel)
    } else {
      outdmin <- do.call(refmodel$div_minimizer, args_divmin)
    }
  }

  return(init_submodl(
    outdmin = outdmin, p_ref = p_ref, refmodel = refmodel,
    predictor_terms = predictor_terms, wobs = refmodel$wobs
  ))
}

# The general path of proj_to_submodl() for the predictor terms `terms_` and the
# draw-wise responses `y`: the submodel formula and data (see
# subset_formula_and_data()) and, if `use_fast`, the output of
# divmin_prepare(). Returns a list with elements `subset`, `fml_divmin` and
# `prep`.
proj_prepare_general <- function(refmodel, terms_, y, y_unqs = NULL,
                                 use_fast = TRUE) {
  subset <- subset_formula_and_data(
    formula = refmodel$formula, terms_ = terms_,
    data = refmodel$fetch_data(), y = y, y_unqs = y_unqs
  )
  subset$data <- set_contrasts(subset$data, refmodel$contrasts)
  # A linear term next to a smooth term of the same variable (`x` and `s(x)`)
  # is dropped (see smooth_covered_terms()). The fitters get `||` group terms
  # as `|` terms (see expand_dbl_bars()):
  fml_divmin <- expand_dbl_bars(
    flatten_formula(subset$formula, duplicates = FALSE,
                    dummies = refmodel$dbl_bar_dummies),
    dummies = refmodel$dbl_bar_dummies
  )
  prep <- if (use_fast) divmin_prepare(fml_divmin, subset$data) else NULL
  return(nlist(subset, fml_divmin, prep))
}

# The cache entry of proj_to_submodl() (the submodel formula and the output of
# divmin_prepare()) for the predictor terms `terms_` and the draw-wise
# responses `y`, from the model matrix of all main-effect terms that the cache
# store `store` keeps (see design_main_effects()). This avoids the data frame of
# subset_formula_and_data() and the model frame and model matrix of each
# submodel. The entry is the same as that of proj_prepare_general(). Returns
# `NULL` if the design does not cover the submodel; then proj_to_submodl()
# takes the general path.
proj_prepare_design <- function(store, refmodel, terms_, y) {
  # The design costs about as much as a few misses of the general path, so it
  # is built at the third miss of a store (for example, project() has only a
  # few misses):
  store$design_misses <- (store$design_misses %||% 0L) + 1L
  if (store$design_misses < 3L) {
    return(NULL)
  }
  # model.matrix() codes the factors with the contrasts of `options()` at the
  # time of the call:
  ctr_opt <- getOption("contrasts")
  if (is.null(store$design_ok) || !identical(store$design_ctr_opt, ctr_opt)) {
    data <- set_contrasts(refmodel$fetch_data(), refmodel$contrasts)
    design <- design_main_effects(refmodel$formula, data)
    # The design stays in the store until the end of the outermost call, and
    # the size limit of the cache (see proj_cache_add()) does not count it, so
    # a large design is not built:
    if (!is.null(design) &&
        as.numeric(utils::object.size(design)) > proj_cache$limit / 4) {
      design <- NULL
    }
    store$design <- design
    store$design_ok <- !is.null(design)
    store$design_ctr_opt <- ctr_opt
    store$design_rn_y <- NULL
    store$design_y_names <- NULL
  }
  if (!store$design_ok) {
    return(NULL)
  }
  # The row names of the data frame of subset_formula_and_data() come from the
  # names of `y` if it has them:
  rn_y <- if (is.null(dim(y))) names(y) else rownames(y)
  if (is.null(store$design_y_names) || !identical(store$design_rn_y, rn_y)) {
    y_names <- tryCatch(
      as.character(attr(data.frame(.z = y, refmodel$fetch_data()),
                        "row.names")),
      error = function(e) NULL
    )
    if (is.null(y_names)) {
      return(NULL)
    }
    store$design_rn_y <- rn_y
    store$design_y_names <- y_names
    # The model matrix has these names as row names:
    if (!identical(rownames(store$design$x), y_names)) {
      rownames(store$design$x) <- y_names
    }
  }
  subset <- subset_formula_and_data(
    formula = refmodel$formula, terms_ = terms_, data = NULL, y = y,
    with_data = FALSE
  )
  fml_divmin <- expand_dbl_bars(
    flatten_formula(subset$formula, duplicates = FALSE,
                    dummies = refmodel$dbl_bar_dummies),
    dummies = refmodel$dbl_bar_dummies
  )
  trms <- extract_terms_response(fml_divmin)
  if (length(trms$group_terms) > 0 || length(trms$additive_terms) > 0) {
    return(NULL)
  }
  formulas <- validate_response_formula(fml_divmin)
  if (length(formulas) < 1) {
    return(NULL)
  }
  shared_x <- shared_x_from_design(formulas, store$design,
                                   store$design_y_names)
  if (is.null(shared_x)) {
    return(NULL)
  }
  return(list(fml_divmin = fml_divmin, prep = nlist(formulas, shared_x)))
}

# Whether proj_to_submodl() may call divmin_multi() instead of divmin(), with
# the arguments `dot_args` for the divergence minimizer. This requires that
# divmin() uses fit_glm_ridge_callback() and the current global options for
# warnings and convergence checks, and that `dot_args` holds no argument of
# divmin() itself.
proj_fast_ok <- function(dot_args) {
  if (!identical(getOption("projpred.glm_fitter", "fit_glm_ridge_callback"),
                 "fit_glm_ridge_callback")) {
    return(FALSE)
  }
  return(!any(names(dot_args) %in% c("throw_warn_sdivmin", "do_check_conv",
                                     "formula", "data", "family", "weights",
                                     "projpred_var", "projpred_ws_aug",
                                     "verbose_divmin")))
}

# Whether the projection onto the submodels of `family` uses the offsets: the
# fits get the offsets, and their response is the reference means with
# offsets. This is the KL projection. Not for the Gaussian family with the
# identity link and not for the latent projection: there, the fits without
# offsets to the reference means without offsets give the same coefficients.
offs_fit_family <- function(family) {
  return(!isTRUE(family$for_latent) &&
           !(identical(family$family, "gaussian") &&
               identical(family$link, "identity")))
}

# Whether proj_to_submodl() and the searches use the offsets of `refmodel` in
# the submodel fits (see offs_fit_family()). Only for projpred's own divergence
# minimizers; a custom `div_minimizer` gets the arguments as before.
proj_offs_fit <- function(refmodel) {
  return(isTRUE(any(refmodel$offset != 0)) &&
           offs_fit_family(refmodel$family) &&
           uses_divmin(refmodel, c("divmin", "divmin_augdat")))
}

# Whether the divergence minimizer of `refmodel` is one of projpred's
# divmin() and divmin_augdat() named in `which`. init_refmodel() gives its
# default minimizer attribute "projpred_default" with the name: in parallel
# workers that load projpred with pkgload::load_all(), identical() of the
# minimizer and divmin() was `FALSE`. A replaced minimizer has no such
# attribute; then identical() decides.
uses_divmin <- function(refmodel, which = "divmin") {
  dflt <- attr(refmodel$div_minimizer, "projpred_default")
  if (is.character(dflt) && length(dflt) == 1) {
    return(dflt %in% which)
  }
  funs <- list(divmin = divmin, divmin_augdat = divmin_augdat)[which]
  return(any(vapply(funs, identical, logical(1), refmodel$div_minimizer)))
}

# Function to prepare the performance evaluation. For each submodel size along
# the predictor ranking, it first fetches the init_submodl() output (of class
# `submodl`) and then calculates the submodel "summary" (precursor quantities)
# for the actual performance evaluation performed by summary.vsel() later.
# `full_ref = TRUE` means that the last element of the predictor ranking gives
# the submodel with all search terms and that this submodel gets the results of
# the reference model (see full_size_ref_ok()). Then this size is not projected:
# its elements `sub_summary`, `mu_j`, `lppd_j` and `dis_sub` are `NULL` (the
# caller sets the results of the reference model), and its `ce` is that of the
# projected reference draws (see ce_ref_self()), or `NA` with `ce_full = FALSE`
# (for the CV folds, which do not use `ce`).
perf_eval <- function(search_path,
                      nterms = c(0, seq_along(search_path$predictor_ranking)),
                      refmodel, refit_prj = FALSE, ndraws, nclusters,
                      reweighting_args = NULL, return_submodls = FALSE,
                      return_preds = FALSE, return_p_ref = FALSE,
                      return_dis_sub = FALSE, refmodel_fulldata = refmodel,
                      indices_test, newdata_test = NULL,
                      offset_test = refmodel_fulldata$offset[indices_test],
                      wobs_test = refmodel_fulldata$wobs[indices_test],
                      y_test = refmodel_fulldata$y[indices_test],
                      y_oscale_test = refmodel_fulldata$y_oscale[indices_test],
                      verbose = FALSE, verbose_line_length = 5,
                      verbose_txt_add = "", full_ref = FALSE, ce_full = TRUE,
                      ...) {
  stopifnot(!(full_ref && return_submodls))
  is_full <- full_ref & nterms == length(search_path$predictor_ranking)
  nterms_in <- nterms
  nterms <- nterms[!is_full]
  # Whether to try perf_eval_gauss() (see below):
  use_gauss_crossprod <- refit_prj && !is.null(reweighting_args) &&
    !return_submodls && !return_preds &&
    getOption("projpred.search_gauss_crossprod", TRUE)
  if (!refit_prj) {
    p_ref <- search_path$p_sel
    # In this case, simply fetch the already computed projections, so don't
    # project again.
    fetch_submodl <- function(size_j, ...) {
      prd_trms_j <- utils::head(search_path$predictor_ranking, size_j)
      outdmin_j <- search_path$outdmins[[size_j + 1]]
      if (is.null(outdmin_j)) {
        # The search did not project onto the submodel with all search terms
        # (argument `skip_full` of .select()), so project now (with the
        # arguments `...` of the evaluation, as for `refit_prj = TRUE`):
        return(proj_to_submodl(predictor_terms = prd_trms_j, p_ref = p_ref,
                               refmodel = refmodel, verbose = verbose, ...))
      }
      return(init_submodl(
        # Re-use the submodel fits from the search:
        outdmin = outdmin_j,
        p_ref = p_ref,
        refmodel = refmodel,
        predictor_terms = prd_trms_j,
        wobs = refmodel$wobs
      ))
    }
  } else {
    # In this case, project again.
    if (is.null(reweighting_args)) {
      p_ref <- get_refdist(refmodel, ndraws = ndraws, nclusters = nclusters,
                           ndraws_kl = ndraws)
    } else {
      # Reweight the clusters (or thinned draws) according to the PSIS weights:
      clust_used_forced <- clust_info(
        ndraws = ndraws,
        nclusters = nclusters,
        S = length(refmodel$wdraws_ref)
      )[["clust_used"]]
      p_clust <- function(as_moments = FALSE) {
        p_ref <- get_p_clust(
          family = refmodel$family, eta = refmodel$eta, mu = refmodel$mu,
          mu_offs = refmodel$mu_offs, dis = refmodel$dis,
          wdraws = reweighting_args$wdraws_ref, cl = reweighting_args$cl_ref,
          clust_used_forced = clust_used_forced, as_moments = as_moments
        )
        if (!as_moments) {
          # (The signs from the full model need the draw matrices, so only
          # the full result gets the cache, see perf_eval_gauss(). The
          # draws of the other dpars get the same weights, see `R/dpars.R`.)
          p_ref <- p_ref_add_dpars(mo_add_cache(p_ref, refmodel), refmodel,
                                   ndraws_kl = ndraws)
        }
        return(p_ref)
      }
      p_ref <- NULL
      if (use_gauss_crossprod && !return_p_ref &&
          !is.null(gauss_crossprod_regul(refmodel, list(...)))) {
        # Without the observations x draws matrices, if possible (p_clust()
        # computes them later if they are needed):
        p_ref <- p_clust(as_moments = TRUE)
      }
      if (is.null(p_ref)) {
        p_ref <- p_clust()
      }
    }
    fetch_submodl <- function(size_j, ...) {
      return(proj_to_submodl(
        predictor_terms = utils::head(search_path$predictor_ranking, size_j),
        p_ref = p_ref, refmodel = refmodel, verbose = verbose, ...
      ))
    }
  }
  verb_out(rep("-", verbose_line_length), "\nRunning the performance evaluation ",
           verbose_txt_add, "with ",
           txt_clust_draws(p_ref[["clust_used"]], p_ref[["nprjdraws"]]),
           " (`refit_prj = ", refit_prj, "`) ...",
           verbose = verbose && !return_submodls)
  out_by_size <- NULL
  if (use_gauss_crossprod) {
    # In the LOO CV with validated search, compute the evaluation of Gaussian
    # submodels from cross-products (`NULL` if this case does not apply):
    out_by_size <- perf_eval_gauss(
      search_path = search_path, nterms = nterms, refmodel = refmodel,
      p_ref = p_ref, refmodel_fulldata = refmodel_fulldata,
      indices_test = indices_test, newdata_test = newdata_test,
      offset_test = offset_test, wobs_test = wobs_test, y_test = y_test,
      y_oscale_test = y_oscale_test, divmin_args = list(...),
      p_ref_full = p_clust
    )
    if (is.null(out_by_size) && isTRUE(p_ref$moments_only)) {
      # The projections below need the full `p_ref`:
      p_ref <- p_clust()
    }
  }
  if (is.null(out_by_size)) out_by_size <- lapply(nterms, function(size_j) {
    # Fetch the init_submodl() output (of class `submodl`) for the submodel at
    # position `size_j + 1` of the predictor ranking:
    submodl <- fetch_submodl(size_j, ...)
    if (return_submodls) {
      # Currently only the case if called from project().
      return(submodl)
    }
    if (return_preds) {
      # Currently only the case if called in loo_varsel()'s `validate_search =
      # FALSE` case.
      mu_j <- refmodel$mu_fun(submodl$outdmin, obs = indices_test,
                              offset = refmodel$offset[indices_test])
      lppd_j <- t(refmodel$family$ll_fun(
        mu_j, submodl$dis, refmodel$y[indices_test], refmodel$wobs[indices_test]
      ))
      # (more than one predicted dpar, see `R/dpars.R`)
      mu_dpars_j <- submodl_mu_dpars(submodl, refmodel, mu = mu_j,
                                     obs = indices_test)
      out_j <- nlist(mu_j, lppd_j, mu_dpars_j)
    } else {
      # Calculate precursor quantities for predictive performance statistic(s)
      # of the submodel at position `size_j + 1` of the predictor ranking:
      mu_j <- refmodel_fulldata$mu_fun(submodl$outdmin,
                                       obs = indices_test,
                                       newdata = newdata_test,
                                       offset = offset_test)
      sub_summary <- weighted_summary_means(
        y_wobs_test = data.frame(y = y_test, y_oscale = y_oscale_test,
                                 wobs = wobs_test),
        data_aux_test = newdata_test %||%
          refmodel_fulldata$fetch_data(obs = indices_test),
        family = refmodel$family,
        wdraws = submodl$wdraws_prj,
        mu = mu_j,
        dis = submodl$dis,
        cl_ref = submodl$cl_ref,
        wdraws_ref = submodl$wdraws_ref,
        lost_sd = submodl_lost_sd(submodl, refmodel),
        # (more than one predicted dpar, see `R/dpars.R`)
        mu_dpars = submodl_mu_dpars(submodl, refmodel_fulldata, mu = mu_j,
                                    obs = indices_test,
                                    newdata = newdata_test)
      )
      out_j <- nlist(sub_summary)
    }
    out_j <- c(out_j, list(ce = submodl[["ce"]]))
    if (return_dis_sub) {
      # Currently only called in loo_varsel()'s `validate_search = FALSE` case.
      out_j <- c(out_j, list(dis_sub = submodl[["dis"]],
                             lost_sd_sub = submodl_lost_sd(submodl, refmodel)))
    }
    return(out_j)
  })
  if (any(is_full)) {
    # The submodel with all search terms is not projected (see above). A
    # `p_ref` without the draw matrices (see perf_eval_gauss()) gives no `ce`;
    # that case (LOO CV with validated search) does not use `ce`:
    out_full <- list(ce = if (!ce_full || isTRUE(p_ref$moments_only)) {
      NA_real_
    } else {
      ce_ref_self(p_ref, refmodel)
    })
    out_all <- vector("list", length(nterms_in))
    out_all[!is_full] <- out_by_size
    out_all[is_full] <- list(out_full)
    out_by_size <- out_all
  }
  verb_out(rep("-", verbose_line_length), verbose = verbose && !return_submodls)
  if (return_submodls) {
    # Currently only called in project().
    return(out_by_size)
  }
  if (return_preds) {
    # Currently only called in loo_varsel()'s `validate_search = FALSE` case.
    out <- list(mu_by_size = lapply(out_by_size, "[[", "mu_j"),
                lppd_by_size = lapply(out_by_size, "[[", "lppd_j"),
                mu_dpars_by_size = lapply(out_by_size, "[[", "mu_dpars_j"))
  } else {
    out <- list(sub_summaries = lapply(out_by_size, "[[", "sub_summary"))
  }
  out <- c(out, list(ce = sapply(out_by_size, "[[", "ce")),
           p_ref[c("clust_used", "nprjdraws")])
  if (return_p_ref) {
    # Currently only called in loo_varsel()'s `validate_search = FALSE` case.
    out <- c(out, nlist(p_ref))
  }
  if (return_dis_sub) {
    # Currently only called in loo_varsel()'s `validate_search = FALSE` case.
    out <- c(out, list(dis_sub = lapply(out_by_size, "[[", "dis_sub"),
                       lost_sd_sub = lapply(out_by_size, "[[", "lost_sd_sub")))
  }
  return(out)
}

# Does the projection for `refmodel` use nb_alternate() (negative binomial
# family and the default divergence minimizer)?
nb_alternates <- function(refmodel) {
  identical(refmodel$family$family, "negbinomial") && uses_divmin(refmodel)
}

# The projection onto a negative binomial submodel: the coefficients depend on
# the shape, so the fit of the coefficients with the shapes fixed (divmin()
# with `projpred_nb_phi`, one shape per projected draw) and the projection of
# the shapes (`family$dis_fun()`, as in init_submodl()) alternate. The start is
# the shape of the reference model (`p_ref$dis`). The loop stops when the
# largest change of log(shape) is below `tol`; attribute `nb_iter` of the
# result is the number of iterations. With offsets, the fit of the coefficients
# gets the offsets in `args_divmin` (see proj_to_submodl()), and the shape step
# uses the means with offsets.
nb_alternate <- function(args_divmin, p_ref, refmodel, tol = 1e-5,
                         maxit = 50L, tol_cycle = 1e-3) {
  if (proj_offs_fit(refmodel) && is.null(args_divmin[["offset"]])) {
    stop("Internal error: nb_alternate() did not get the offsets. Please ",
         "notify the package maintainer.")
  }
  p_ref_offs <- p_ref
  p_ref_offs$mu <- p_ref$mu_offs
  phi <- as.numeric(p_ref$dis)
  phi[phi == Inf] <- nb_phi_max()
  phi[!is.finite(phi) | phi <= 0] <- 1
  phi <- pmin(phi, nb_phi_max())
  # Monotonic projection of mo() terms: whether the sign constraint applies to
  # a draw depends on the shape, and near the switch point the decision and
  # the shape can alternate without end. A draw in such a cycle (its decision
  # changes, and an earlier iteration, not the last one, had the same decision
  # and shape within `tol_cycle` on the log scale) keeps the constraint in the
  # later iterations, so that its decision no longer changes. `tol_cycle` is
  # much larger than `tol` and much smaller than the change of the shape
  # between the two decisions:
  mo_force <- NULL
  if (!is.null(args_divmin$projpred_mo_signs)) {
    mo_force <- rep(FALSE, length(phi))
    # The decisions and the log shapes of the earlier iterations (rows):
    mo_cons_hist <- NULL
    mo_lphi_hist <- NULL
  }
  for (it in seq_len(maxit)) {
    outdmin <- do.call(divmin, c(args_divmin, list(projpred_nb_phi = phi),
                                 if (!is.null(mo_force)) {
                                   list(projpred_mo_force = mo_force)
                                 }))
    if (!is.null(mo_force)) {
      cons <- vapply(outdmin, function(fit) isTRUE(fit$mo_constrained),
                     logical(1))
      n_hist <- NROW(mo_cons_hist)
      if (n_hist >= 2) {
        changed <- cons != mo_cons_hist[n_hist, ]
        earlier <- seq_len(n_hist - 1)
        same <- t(mo_cons_hist[earlier, , drop = FALSE]) == cons &
          abs(t(mo_lphi_hist[earlier, , drop = FALSE]) - log(phi)) < tol_cycle
        mo_force <- mo_force | (changed & rowSums(same) > 0)
      }
      mo_cons_hist <- rbind(mo_cons_hist, cons)
      mo_lphi_hist <- rbind(mo_lphi_hist, log(phi))
    }
    mu <- refmodel$mu_fun(outdmin, offset = refmodel$offset)
    if (anyNA(mu) || any(mu <= 0)) {
      stop("The negative binomial projection gave submodel means <= 0. Use ",
           "the log link.", call. = FALSE)
    }
    phi_new <- refmodel$family$dis_fun(p_ref_offs, nlist(mu, dis = phi),
                                       refmodel$wobs)
    change <- max(abs(log(phi_new) - log(phi)))
    phi <- phi_new
    if (change < tol) {
      return(structure(outdmin, nb_iter = it))
    }
  }
  warning("The projection of the negative binomial shape did not converge ",
          "in ", maxit, " iterations (largest change of log(shape) in the ",
          "last iteration: ", signif(change, 3), ").", call. = FALSE)
  outdmin
}

# Process the output of the `div_minimizer` function (see init_refmodel()) to
# create an object of class `submodl`.
init_submodl <- function(outdmin, p_ref, refmodel, predictor_terms, wobs) {
  if (n_dpars(refmodel) > 1L) {
    # (see `R/dpars.R`)
    return(init_submodl_dpars(outdmin, p_ref = p_ref, refmodel = refmodel,
                              predictor_terms = predictor_terms, wobs = wobs))
  }
  p_ref$mu <- p_ref$mu_offs
  if (!(all(is.na(p_ref$var)) ||
        refmodel$family$family %in% c("gaussian", "Student_t"))) {
    stop("For family `", refmodel$family$family, "()`, init_submodl() might ",
         "have to be adapted, depending on whether family$predvar() is ",
         "invariant with respect to offsets (this would be OK and does not ",
         "need an adaptation) or not (this would need an adaptation).")
  }
  if (refmodel$family$family == "Student_t") {
    stop("The deprecated `Student_t()` family is not supported for the ",
         "projection. For a Student-t reference model, use the latent ",
         "projection (see the latent-projection vignette).")
  }

  mu <- refmodel$mu_fun(outdmin, offset = refmodel$offset)
  dis <- refmodel$family$dis_fun(p_ref, nlist(mu), wobs)
  ce <- weighted.mean(
    refmodel$family$ce(p_ref,
                       nlist(weights = wobs),
                       nlist(mu, dis)),
    p_ref$wdraws_prj
  )
  lost_sd <- latent_lost_sd(refmodel$family, p_ref = p_ref, mu = mu,
                            wobs = wobs)
  return(structure(
    nlist(dis, lost_sd, ce, wdraws_prj = p_ref$wdraws_prj,
          const_wdraws_prj = p_ref$const_wdraws_prj, predictor_terms, outdmin,
          cl_ref = p_ref$cl, wdraws_ref = p_ref$wdraws_orig,
          clust_used = p_ref$clust_used, nprjdraws = p_ref$nprjdraws),
    class = "submodl"
  ))
}
