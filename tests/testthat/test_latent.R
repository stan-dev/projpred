# Setup -------------------------------------------------------------------

withr::local_preserve_seed()

# latent.R ----------------------------------------------------------------

set.seed(seed2_tst)

S <- 100L
P <- 3L
draws <- matrix(rnorm(S * P), nrow = S, ncol = P)

S_cl <- 10L
cl_draws <- sample.int(S_cl, size = S, replace = TRUE)
w_draws <- rgamma(S, shape = 4)

S_th <- 50L
idxs_thin <- round(seq(1, S, length.out = S_th))
th_draws <- rep(NA, S)
th_draws[idxs_thin] <- seq_len(S_th)

## cl_agg -----------------------------------------------------------------

test_that("cl_agg() with default arguments is the identity", {
  expect_equal(draws, cl_agg(draws), tolerance = .Machine$double.eps)
})

test_that(paste(
  "cl_agg() gives the correct output structure for clustering with constant",
  "(default) weights"
), {
  draws_cl <- cl_agg(draws, cl = cl_draws)
  expect_identical(dim(draws_cl), c(S_cl, P))
})

test_that(paste(
  "cl_agg() gives the correct output structure for clustering with nonconstant",
  "weights"
), {
  draws_cl <- cl_agg(draws, cl = cl_draws, wdraws = w_draws)
  expect_identical(dim(draws_cl), c(S_cl, P))
})

test_that(paste(
  "cl_agg() gives the correct output structure for thinning (with constant",
  "(default) weights)"
), {
  draws_th <- cl_agg(draws, cl = th_draws)
  expect_identical(dim(draws_th), c(S_th, P))
})

test_that("cl_agg() gives the results of a loop over the clusters", {
  skip_on_cran()
  # The loop over the clusters (the reference for the computation in one pass):
  cl_agg_loop <- function(draws, cl = seq_len(nrow(draws)),
                          wdraws = rep(1, nrow(draws)), eps_wdraws = 0) {
    n_cl <- max(cl, na.rm = TRUE)
    do.call(rbind, lapply(seq_len(n_cl), function(i_cl) {
      idxs_draws_i <- which(cl == i_cl)
      wdraws_i <- wdraws[idxs_draws_i] / sum(wdraws[idxs_draws_i]) *
        (1 - eps_wdraws)
      wdraws_i %*% draws[idxs_draws_i, , drop = FALSE]
    }))
  }
  draws_nm <- draws
  dimnames(draws_nm) <- list(paste0("d", seq_len(S)), paste0("p", seq_len(P)))
  # No random numbers here (later tests use the random number state):
  draws_int <- matrix(rep_len(c(3L, 7L, 1L, 9L, 4L), S * P), nrow = S)
  draws_lgl <- draws_int > 4L
  draws_onecol <- draws[, 1, drop = FALSE]
  colnames(draws_onecol) <- "prec"
  perm <- order(sin(seq_len(S)))
  cl_list <- list(singleton = seq_len(S), perm = perm,
                  perm_dbl = as.numeric(perm), cl = cl_draws,
                  thin = th_draws,
                  empty = replace(cl_draws, cl_draws == 3L, 4L))
  w_list <- list(const = rep(1, S), gamma = w_draws,
                 zero = replace(w_draws, 5, 0),
                 inf = replace(w_draws, 5, Inf), na = replace(w_draws, 5, NA))
  draws_list <- list(dbl = draws, named = draws_nm, int = draws_int,
                     lgl = draws_lgl, onecol = draws_onecol,
                     draws_matrix = posterior::as_draws_matrix(draws))
  for (cl_nm in names(cl_list)) {
    for (w_nm in names(w_list)) {
      for (d_nm in names(draws_list)) {
        for (eps in c(0, 0.1)) {
          args <- list(draws_list[[d_nm]], cl = cl_list[[cl_nm]],
                       wdraws = w_list[[w_nm]], eps_wdraws = eps)
          expect_identical(do.call(cl_agg, args), do.call(cl_agg_loop, args),
                           info = paste(cl_nm, w_nm, d_nm, eps))
        }
      }
    }
  }
  # Large cluster indices as doubles (match() compares numbers):
  draws_3 <- draws[1:3, ]
  expect_identical(cl_agg(draws_3, cl = c(1, 2, 1e5)),
                   cl_agg_loop(draws_3, cl = c(1, 2, 1e5)))
  # Invalid arguments:
  msg_cl <- "^`cl` must be a vector of 3 cluster indices"
  for (cl in list(c(0, 0, 0), c(0.5, 0.5, 0.2), c(1, 2 + 1e-14, 3),
                  c(1, 2), c(NA, NA, NA), c("1", "2", "3"))) {
    expect_error(cl_agg(draws_3, cl = cl), msg_cl, info = deparse(cl))
  }
  expect_error(cl_agg(draws_3, eps_wdraws = NA),
               "^`eps_wdraws` must be a number")
  expect_error(cl_agg(draws_3, eps_wdraws = 2),
               "^`eps_wdraws` must be a number between 0 and 1")
  expect_error(cl_agg(matrix(as.character(draws_3), nrow = 3)),
               "^`draws` must be a numeric matrix, not a character matrix")
  expect_error(cl_agg(as.vector(draws_3), cl = 1:3),
               "^`draws` must be a numeric matrix")
  expect_error(cl_agg(draws_3, wdraws = NULL),
               "^`wdraws` must be a numeric vector of 3 weights")
  expect_error(cl_agg(draws_3, wdraws = c(1, 1)),
               "^`wdraws` must be a numeric vector of 3 weights")
})

# Linear predictors -------------------------------------------------------

test_that(paste(
  "for the latent projection, `<refmodel_object>$mu` is the same as",
  "`<refmodel_object>$eta`"
), {
  skip_if_not(run_prj)
  tstsetups <- grep("\\.latent\\.", names(args_prj), value = TRUE)
  for (tstsetup in kept_tst("prj", tstsetups)) {
    args_prj_i <- args_prj[[tstsetup]]
    refmod_crr <- get_ref(args_prj_i$tstsetup_ref)
    expect_identical(refmod_crr$mu, refmod_crr$eta, info = tstsetup)
  }
})

test_that(paste(
  "`<refmodel_object>$eta` in case of the `brnll` family is the same",
  "no matter whether `<refmodel_object>` was set up for the latent or the",
  "traditional projection"
), {
  skip_if_not(run_prj)
  tstsetups <- grep("\\.brnll\\..*\\.latent\\.", names(args_prj), value = TRUE)
  for (tstsetup in kept_tst("prj", tstsetups)) {
    tstsetup_trad <- sub("\\.latent\\.", ".trad_compare.", tstsetup)
    if (!tstsetup_trad %in% names(args_prj) ||
        is_dropped_tst("prj", tstsetup_trad)) next

    args_prj_i <- args_prj[[tstsetup]]
    args_prj_i_trad <- args_prj[[tstsetup_trad]]
    refmod_crr <- get_ref(args_prj_i$tstsetup_ref)
    refmod_crr_trad <- get_ref(args_prj_i_trad$tstsetup_ref)

    expect_identical(refmod_crr$eta, refmod_crr_trad$eta, info = tstsetup)
  }
})

# Comparison with traditional projection ----------------------------------

## Clustering -------------------------------------------------------------

test_that(paste(
  "clustering `<refmodel_object>$mu` in case of the `brnll` family is the same",
  "no matter whether `<refmodel_object>` was set up for the latent or the",
  "traditional projection"
), {
  skip_if_not(run_prj)
  withr::local_preserve_seed()
  tstsetups <- grep("\\.brnll\\..*\\.latent\\.", names(args_prj), value = TRUE)
  for (tstsetup in kept_tst("prj", tstsetups)) {
    tstsetup_trad <- sub("\\.latent\\.", ".trad_compare.", tstsetup)
    if (!tstsetup_trad %in% names(args_prj) ||
        is_dropped_tst("prj", tstsetup_trad)) next

    args_prj_i <- args_prj[[tstsetup]]
    args_prj_i_trad <- args_prj[[tstsetup_trad]]
    refmod_crr <- get_ref(args_prj_i$tstsetup_ref)
    refmod_crr_trad <- get_ref(args_prj_i_trad$tstsetup_ref)
    set.seed(args_prj_i$seed)
    pref_lat <- get_refdist(refmod_crr,
                            ndraws = args_prj_i$ndraws,
                            nclusters = args_prj_i$nclusters)
    set.seed(args_prj_i_trad$seed)
    pref_trad <- get_refdist(refmod_crr_trad,
                             ndraws = args_prj_i_trad$ndraws,
                             nclusters = args_prj_i_trad$nclusters)

    expect_identical(
      pref_lat[setdiff(names(pref_lat),
                       c("mu", "mu_offs", "var", "dis", "cl_eta_var"))],
      pref_trad[setdiff(names(pref_trad),
                        c("mu", "mu_offs", "var", "dis", "cl_eta_var"))],
      info = tstsetup
    )

    mu_lat_oscale <- refmod_crr$family$latent_ilink(t(refmod_crr$mu))
    mu_lat_oscale_cl <- sapply(
      seq_len(max(pref_lat$cl, na.rm = TRUE)),
      function(cl_idx) {
        # We don't use `eps` here, so there are minor differences compared to
        # .get_pclust():
        colMeans(mu_lat_oscale[which(pref_lat$cl == cl_idx), , drop = FALSE])
      }
    )
    expect_equal(mu_lat_oscale_cl, pref_trad$mu, tolerance = 1e-9,
                 info = tstsetup)

    mu_offs_lat_oscale <- refmod_crr$family$latent_ilink(t(refmod_crr$mu_offs))
    mu_offs_lat_oscale_cl <- sapply(
      seq_len(max(pref_lat$cl, na.rm = TRUE)),
      function(cl_idx) {
        # We don't use `eps` here, so there are minor differences compared to
        # .get_pclust():
        colMeans(
          mu_offs_lat_oscale[which(pref_lat$cl == cl_idx), , drop = FALSE]
        )
      }
    )
    expect_equal(mu_offs_lat_oscale_cl, pref_trad$mu_offs, tolerance = 1e-9,
                 info = tstsetup)
  }
})

## Gaussian family --------------------------------------------------------

test_that(paste(
  "for the gaussian() family, the latent projection is the same as the",
  "traditional projection (when setting `dis` appropriately)"
), {
  skip_if_not(run_prj)
  tstsetups <- grep("\\.gauss\\.", names(args_prj), value = TRUE)
  if (any(grepl("\\.without_wobs\\.", tstsetups))) {
    message("The test \"for the gaussian() family, the latent projection is ",
            "the same as the traditional projection (when setting `dis` ",
            "appropriately)\" could be simplified.")
    tstsetups <- grep("\\.without_wobs\\.", tstsetups, value = TRUE,
                      invert = TRUE)
  }
  if (any(grepl("^brms\\.", tstsetups))) {
    message("The test \"for the gaussian() family, the latent projection is ",
            "the same as the traditional projection (when setting `dis` ",
            "appropriately)\" could be extended (to `brmsfit`s).")
    tstsetups <- grep("^brms\\.", tstsetups, value = TRUE, invert = TRUE)
  }
  fits_no_wobs <- NULL
  for (tstsetup in kept_tst("prj", tstsetups)) {
    args_prj_i <- args_prj[[tstsetup]]
    ndr_ncl <- ndr_ncl_dtls(args_prj[[tstsetup]])
    if (!args_prj_i$tstsetup_fit %in% names(fits_no_wobs)) {
      args_fit_i <- args_fit[[args_prj_i$tstsetup_fit]]
      args_fit_i$weights <- NULL
      fit_fun_crr <- switch(args_fit_i$mod_nm,
                            "glm" = "stan_glm",
                            "glmm" = "stan_glmer",
                            "stan_gamm4")
      fits_no_wobs[[args_prj_i$tstsetup_fit]] <- suppressWarnings(
        do.call(get(fit_fun_crr, asNamespace(args_fit_i$pkg_nm)),
                excl_nonargs(args_fit_i))
      )
      rm(args_fit_i)
      rm(fit_fun_crr)
    }
    fit_crr <- fits_no_wobs[[args_prj_i$tstsetup_fit]]
    dis_crr <- as.matrix(fit_crr)[, "sigma"]
    refmod_crr_trad <- suppressMessages(do.call(get_refmodel, c(
      list(object = fit_crr),
      excl_nonargs(args_ref[[args_prj_i$tstsetup_ref]])
    )))
    prj_crr_trad <- do.call(project, c(
      list(object = refmod_crr_trad),
      excl_nonargs(args_prj_i)
    ))
    refmod_crr_lat <- suppressMessages(do.call(get_refmodel, c(
      list(object = fit_crr),
      excl_nonargs(args_ref[[args_prj_i$tstsetup_ref]]),
      list(latent = TRUE, dis = dis_crr)
    )))
    prj_crr_lat <- do.call(project, c(
      list(object = refmod_crr_lat),
      excl_nonargs(args_prj_i)
    ))
    tstsetup_mod <- sub("\\.with_wobs\\.", ".without_wobs.", tstsetup)
    prjmat_crr_lat <- as.matrix(
      prj_crr_lat,
      allow_nonconst_wdraws_prj = ndr_ncl$clust_used_gt1
    )
    prjmat_crr_trad <- as.matrix(
      prj_crr_trad,
      allow_nonconst_wdraws_prj = ndr_ncl$clust_used_gt1
    )
    expect_identical(prjmat_crr_lat, prjmat_crr_trad, info = tstsetup_mod)
    prj_el_excl <- c("outdmin", "refmodel")
    expect_identical(prj_crr_lat[setdiff(names(prj_crr_lat), prj_el_excl)],
                     prj_crr_trad[setdiff(names(prj_crr_trad), prj_el_excl)],
                     info = tstsetup_mod)
  }
})

# Censored observations ---------------------------------------------------

test_that(paste0(
  "it is possible to handle censored observations in `latent_ll_oscale`"
), {
  tstsetups <- Filter(function(tstsetup) {
    isTRUE(args_ref[[tstsetup]]$latent)
  }, names(args_ref))
  tstsetups <- kept_tst("ref", tstsetups, 1)
  for (tstsetup in tstsetups) {
    refmod_i <- get_ref(tstsetup)
    refmod_i$family$latent_ll_oscale <- structure(
      function(ilpreds,
               dis = rep(NA, nrow(ilpreds)),
               y_oscale,
               wobs = rep(1, ncol(ilpreds)),
               cens,
               cl_ref,
               wdraws_ref = rep(1, length(cl_ref))) {
        return(matrix(cens,
                      nrow = nrow(as.matrix(refmod_i$fit)),
                      ncol = length(cens),
                      byrow = TRUE))
      },
      cens_var = ~ dummy_cens_var
    )
    dat_cens_dummy <- head(refmod_i$fetch_data(), 3)
    dat_cens_dummy$dummy_cens_var <- rep(log(0.5), nrow(dat_cens_dummy))
    refpred_cens_dummy <- predict(refmod_i,
                                  newdata = dat_cens_dummy,
                                  ynew = rep(1, nrow(dat_cens_dummy)))
    expect_equal(refpred_cens_dummy, rep(log(0.5), nrow(dat_cens_dummy)))
  }
})

## Observation weights ----------------------------------------------------

test_that(paste(
  "the latent projection stops for binomial trials as observation weights,",
  "the augmented-data projection for binomial trials > 1, and both name the",
  "workarounds"
), {
  set.seed(5301)
  n <- 30
  ndraws <- 20
  dat <- data.frame(x1 = rnorm(n), trials = sample(2:10, n, replace = TRUE))
  dat$y <- rbinom(n, dat$trials, plogis(0.5 * dat$x1))
  fit <- list(beta = rbind(rnorm(ndraws, 0, 0.1), rnorm(ndraws, 0.5, 0.1)),
              data = dat)
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) fit$data else newdata
    model.matrix(~ x1, nd) %*% fit$beta
  }
  extract_model_data <- function(object, newdata, wrhs = NULL, orhs = NULL,
                                 extract_y = TRUE) {
    y_wobs_offs(newdata = newdata, wrhs = wrhs %||% ~ trials, orhs = orhs,
                resp_form = if (extract_y) ~ y else NULL)
  }
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  # Trials as observation weights (as in a brms model with `trials()`):
  expect_error(
    init_refmodel(
      fit, data = dat, formula = y ~ x1, family = binomial(),
      ref_predfun = ref_predfun, extract_model_data = extract_model_data,
      dis = rep(1, ndraws), latent = TRUE
    ),
    paste("latent projection may not be combined with observation weights",
          "\\(other than 1\\)\\. For the binomial family,",
          ".*2-column response .*`latent_oscale_vars`.*\\(`latent = FALSE`\\)")
  )
  # Trials in a 2-column response, augmented-data projection. The message does
  # not name the traditional projection, which reads only the first column
  # with the default `extract_model_data`:
  err_2col_aug <- tryCatch(
    init_refmodel(
      fit, data = dat, formula = cbind(y, trials - y) ~ x1,
      family = binomial(), ref_predfun = ref_predfun,
      augdat_y_unqs = c("0", "1"), augdat_link = augdat_link_binom,
      augdat_ilink = augdat_ilink_binom
    ),
    error = function(e) conditionMessage(e)
  )
  expect_match(err_2col_aug, paste(
    "augmented-data projection may not be combined with a 2-column",
    "response\\. As a workaround, de-aggregate"
  ))
  expect_no_match(err_2col_aug, "traditional", fixed = TRUE)
})

test_that(paste(
  "check_wobs_aug_lat() names the workarounds only for the binomial family"
), {
  wobs <- c(1, 3)
  fam_lat_binom <- extend_family(binomial(), latent = TRUE)
  fam_lat_poiss <- extend_family(poisson(), latent = TRUE)
  fam_aug_binom <- extend_family(binomial(),
                                 augdat_y_unqs = c("0", "1"),
                                 augdat_link = augdat_link_binom,
                                 augdat_ilink = augdat_ilink_binom)
  fam_trad_binom <- extend_family(binomial())
  expect_error(check_wobs_aug_lat(fam_lat_binom, wobs),
               "latent projection .*`latent_oscale_vars`.*`latent = FALSE`")
  err_aug <- tryCatch(check_wobs_aug_lat(fam_aug_binom, wobs),
                      error = function(e) conditionMessage(e))
  expect_match(err_aug, "augmented-data projection .*traditional .*de-aggregate")
  expect_no_match(err_aug, "latent = FALSE", fixed = TRUE)
  err_poiss <- tryCatch(check_wobs_aug_lat(fam_lat_poiss, wobs),
                        error = function(e) conditionMessage(e))
  expect_match(err_poiss, "latent projection may not be combined",
               fixed = TRUE)
  expect_no_match(err_poiss, "de-aggregate", fixed = TRUE)
  expect_true(check_wobs_aug_lat(fam_lat_binom, c(1, 1)))
  expect_true(check_wobs_aug_lat(fam_trad_binom, wobs))
})

# The brms families with `trials()` other than binomial(), and a family object
# with such a name. The object is sufficient: extend_family() reads the name
# from `family$family`, and the link from binomial():
fams_trials_tst <- c("beta_binomial", "zero_inflated_binomial",
                     "zero_inflated_beta_binomial")
fam_trials_tst <- function(fam_nm) {
  fam <- binomial()
  fam$family <- fam_nm
  fam
}

test_that(paste(
  "extend_family() stops for the brms families with `trials()` other than",
  "binomial() in the traditional projection"
), {
  expect_setequal(fams_trials_brms(), fams_trials_tst)
  for (fam_nm in fams_trials_tst) {
    expect_error(
      extend_family(fam_trials_tst(fam_nm), latent = FALSE),
      paste0("Currently, projpred does not support the brms family `",
             fam_nm, "()` in the traditional projection. Use ",
             "`latent = TRUE` (with observation weights of 1) instead."),
      fixed = TRUE, info = fam_nm
    )
  }
})

test_that(paste(
  "extend_family() accepts the brms families with `trials()` other than",
  "binomial() in the latent projection"
), {
  for (fam_nm in fams_trials_tst) {
    fam <- fam_trials_tst(fam_nm)
    # Without response-scale functions, projpred uses functions that return
    # `NA`s and says so in messages:
    suppressMessages(expect_message(
      fam_lat <- extend_family(fam, latent = TRUE),
      "the expected values of the response depend on the numbers of trials",
      fixed = TRUE, info = fam_nm
    ))
    expect_identical(fam_lat$family, "gaussian", info = fam_nm)
    expect_identical(fam_lat$family_oscale, fam_nm, info = fam_nm)
    expect_identical(fam_lat$link_oscale, "logit", info = fam_nm)
    expect_true(fam_lat$for_latent, info = fam_nm)
    lpreds <- matrix(c(-1, 0, 1, 2), nrow = 2)
    expect_identical(fam_lat$latent_ilink(lpreds, cl_ref = 1:2),
                     matrix(NA_real_, nrow = 2, ncol = 2), info = fam_nm)
    expect_true(all(is.na(fam_lat$latent_ll_oscale(
      lpreds, y_oscale = c(1, 2), cens = NULL, cl_ref = 1:2
    ))), info = fam_nm)
    expect_true(all(is.na(fam_lat$latent_ppd_oscale(
      lpreds, cl_ref = 1:2, idxs_prjdraws = 1:2
    ))), info = fam_nm)
    # The `NA` function keeps the dimnames:
    lpreds_nms <- lpreds
    dimnames(lpreds_nms) <- list(c("a", "b"), c("c", "d"))
    expect_identical(dimnames(fam_lat$latent_ilink(lpreds_nms, cl_ref = 1:2)),
                     dimnames(lpreds_nms), info = fam_nm)
    # Observation weights other than 1 (the numbers of trials) give an error
    # that names them:
    expect_error(check_wobs_aug_lat(fam_lat, c(20, 20)),
                 "probably the numbers of trials", info = fam_nm)
    expect_true(check_wobs_aug_lat(fam_lat, c(1, 1)), info = fam_nm)
    # A user-supplied `latent_ilink` is used, without the message:
    ilink_user <- function(lpreds, cl_ref,
                           wdraws_ref = rep(1, length(cl_ref))) {
      20 * plogis(lpreds)
    }
    suppressMessages(expect_no_message(
      fam_usr <- extend_family(fam_trials_tst(fam_nm), latent = TRUE,
                               latent_ilink = ilink_user),
      message = "numbers of trials"
    ))
    expect_identical(fam_usr$latent_ilink(lpreds, cl_ref = 1:2),
                     20 * plogis(lpreds), info = fam_nm)
  }
})

test_that(paste(
  "get_refmodel() with `latent = TRUE` and without `dis` gives no message",
  "about the `NA` dispersion, and as.matrix.projection() has no `sigma` column"
), {
  skip_if_not_installed("rstanarm")
  set.seed(4521)
  dat <- data.frame(y = rpois(30, 2), x1 = rnorm(30), x2 = rnorm(30))
  fit <- suppressWarnings(rstanarm::stan_glm(
    y ~ x1 + x2, family = poisson(), data = dat, chains = 1, iter = 200,
    refresh = 0, seed = 7412
  ))
  expect_no_message(
    refm <- get_refmodel(fit, latent = TRUE),
    message = "will consist of only `NA`s"
  )
  expect_all_true_tst(is.na(refm$dis))
  # Without a latent dispersion, as.matrix() has no `sigma` column:
  prj <- project(refm, predictor_terms = "x1", ndraws = 20, verbose = 0)
  expect_false("sigma" %in% colnames(as.matrix(prj)))
  expect_false(
    "sigma" %in% posterior::variables(posterior::as_draws_matrix(prj))
  )
  # With a latent dispersion, it has one:
  refm_dis <- suppressMessages(
    get_refmodel(fit, latent = TRUE, dis = rep(1, length(refm$dis)))
  )
  prj_dis <- project(refm_dis, predictor_terms = "x1", ndraws = 20,
                     verbose = 0)
  expect_true("sigma" %in% colnames(as.matrix(prj_dis)))
})

## Expected values (`latent_epred`) ----------------------------------------

# A log-normal latent reference model with fixed draws. The output of
# `latent_ilink` is `meanlog`, and `latent_epred` (if used) gives the mean.
# With an environment `count_env`, `count_env$n` counts the calls of
# `ref_predfun` for the training data.
cre_ref_lnorm <- function(use_epred = TRUE, epred = NULL, count_env = NULL) {
  withr::local_seed(5302)
  n <- 40
  S <- 30
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  dat$y <- rlnorm(n, meanlog = 0.5 * dat$x1, sdlog = 0.5)
  fit <- list(beta = rbind(rnorm(S, 0, 0.05), rnorm(S, 0.5, 0.05),
                           rnorm(S, 0, 0.05)),
              data = dat)
  sigma <- rgamma(S, shape = 50, rate = 100)
  ref_predfun <- function(fit, newdata = NULL) {
    if (is.null(newdata) && !is.null(count_env)) {
      count_env$n <- count_env$n + 1L
    }
    nd <- if (is.null(newdata)) fit$data else newdata
    model.matrix(~ x1 + x2, nd) %*% fit$beta
  }
  ilink <- function(lpreds, cl_ref, wdraws_ref = rep(1, length(cl_ref))) {
    lpreds
  }
  ll <- function(ilpreds, dis, y_oscale, wobs = rep(1, ncol(ilpreds)), cens,
                 cl_ref, wdraws_ref = rep(1, length(cl_ref))) {
    y_mat <- matrix(y_oscale, nrow(ilpreds), ncol(ilpreds), byrow = TRUE)
    dlnorm(y_mat, meanlog = ilpreds, sdlog = dis, log = TRUE)
  }
  ppd <- function(ilpreds_resamp, dis_resamp,
                  wobs = rep(1, ncol(ilpreds_resamp)), cl_ref,
                  wdraws_ref = rep(1, length(cl_ref)), idxs_prjdraws) {
    matrix(rlnorm(length(ilpreds_resamp), ilpreds_resamp, dis_resamp),
           nrow(ilpreds_resamp))
  }
  if (is.null(epred)) {
    epred <- function(ilpreds, dis, cl_ref,
                      wdraws_ref = rep(1, length(cl_ref))) {
      exp(ilpreds + dis^2 / 2)
    }
  }
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  ref <- init_refmodel(
    fit, data = dat, formula = y ~ x1 + x2, family = gaussian(),
    ref_predfun = ref_predfun, dis = sigma, latent = TRUE,
    latent_ilink = ilink, latent_ll_oscale = ll, latent_ppd_oscale = ppd,
    latent_epred = if (use_epred) epred
  )
  list(ref = ref, dat = dat, sigma = sigma, fit = fit,
       ref_predfun = ref_predfun, eta = ref_predfun(fit))
}

# Muffles the Pareto k warnings of the small LOO CV runs below.
muffle_pareto <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("Pareto", conditionMessage(w), ignore.case = TRUE)) {
      invokeRestart("muffleWarning")
    }
  })
}

test_that(paste(
  "without offsets, init_refmodel() and the LOO CV of the latent projection",
  "reuse the latent linear predictors instead of calling ref_predfun() again"
), {
  skip_on_cran()
  # Global option `projpred.mlvl_proj_ref_new` turns the reuse off. Without
  # group-level terms, it does not change the predictions, so it gives the
  # results without the reuse:
  run_case <- function(ref_new, ref_new_cv = ref_new) {
    withr::local_options(projpred.mlvl_proj_ref_new = ref_new)
    cnt <- new.env()
    cnt$n <- 0L
    ref <- cre_ref_lnorm(count_env = cnt)$ref
    n_init <- cnt$n
    withr::local_options(projpred.mlvl_proj_ref_new = ref_new_cv)
    cvvs <- muffle_pareto(cv_varsel(
      ref, cv_method = "LOO", validate_search = FALSE, nclusters_pred = 5,
      method = "forward", verbose = FALSE, seed = 42
    ))
    list(ref = ref, cvvs = cvvs, n_init = n_init, n_cv = cnt$n - n_init)
  }
  res_new <- run_case(FALSE)
  res_old <- run_case(TRUE)
  expect_identical(res_new$n_init, res_old$n_init - 1L)
  expect_identical(res_new$n_cv, res_old$n_cv - 1L)
  # A reference model built with the option is not reused also if the option
  # is unset later (the draws of `mu_offs` can come from new group levels):
  res_mixed <- run_case(TRUE, ref_new_cv = FALSE)
  expect_identical(res_mixed$n_cv, res_old$n_cv)
  expect_equal(res_mixed$cvvs$summaries, res_old$cvvs$summaries,
               tolerance = 1e-14)
  expect_equal(res_new$ref$eta, res_old$ref$eta, tolerance = 0)
  expect_equal(res_new$ref$y, res_old$ref$y, tolerance = 0)
  expect_equal(res_new$cvvs$summaries, res_old$cvvs$summaries,
               tolerance = 1e-14)
  expect_identical(ranking(res_new$cvvs)$fulldata,
                   ranking(res_old$cvvs)$fulldata)
})

test_that(paste(
  "`latent_epred` gives the response-scale predictions of predict.refmodel(),",
  "proj_linpred() and proj_epred(), and does not change the log-likelihood"
), {
  r_e <- cre_ref_lnorm()
  r_p <- cre_ref_lnorm(use_epred = FALSE)
  # predict.refmodel():
  epred_ref <- exp(t(r_e$eta) + r_e$sigma^2 / 2)
  expect_equal(unname(predict(r_e$ref, type = "response")),
               unname(colMeans(epred_ref)))
  expect_equal(unname(predict(r_p$ref, type = "response")),
               unname(colMeans(t(r_p$eta))))
  expect_equal(predict(r_e$ref, ynew = r_e$dat$y),
               predict(r_p$ref, ynew = r_p$dat$y))
  # proj_linpred() and proj_epred(), with all draws:
  prj_e <- project(r_e$ref, predictor_terms = "x1", ndraws = 30,
                   verbose = FALSE)
  prj_p <- project(r_p$ref, predictor_terms = "x1", ndraws = 30,
                   verbose = FALSE)
  pl_lat <- proj_linpred(prj_e, transform = FALSE)$pred
  pl_e <- proj_linpred(prj_e, transform = TRUE)
  pl_p <- proj_linpred(prj_p, transform = TRUE)
  expect_equal(pl_e$pred, exp(pl_lat + prj_e$dis^2 / 2))
  expect_equal(pl_p$pred, pl_lat)
  expect_equal(pl_e$lpd, pl_p$lpd)
  expect_equal(proj_epred(prj_e), pl_e$pred)
  pl_e_int <- proj_linpred(prj_e, transform = TRUE, integrated = TRUE)$pred
  expect_equal(unname(c(pl_e_int)), unname(colMeans(pl_e$pred)))
  # With clusters, `latent_epred` gets the projected `dis` of the clusters:
  prj_c <- project(r_e$ref, predictor_terms = "x1", nclusters = 10, seed = 1,
                   verbose = FALSE)
  pl_lat_c <- proj_linpred(prj_c, transform = FALSE,
                           allow_nonconst_wdraws_prj = TRUE)$pred
  pl_e_c <- proj_linpred(prj_c, transform = TRUE,
                         allow_nonconst_wdraws_prj = TRUE)$pred
  expect_length(prj_c$dis, 10)
  expect_equal(unclass(pl_e_c), unclass(exp(pl_lat_c + prj_c$dis^2 / 2)))
})

test_that(paste(
  "`latent_epred` gives the expected values for `\"mse\"`, `\"rmse\"` and",
  "`\"R2\"` in varsel() and cv_varsel(), and does not change the lppd"
), {
  skip_on_cran()
  r_e <- cre_ref_lnorm()
  r_p <- cre_ref_lnorm(use_epred = FALSE)
  # With all draws (`ndraws_pred = 30`), the submodel projections are the
  # same as those of project():
  vs_e <- varsel(r_e$ref, nterms_max = 2, ndraws_pred = 30, seed = 1,
                 verbose = FALSE)
  vs_p <- varsel(r_p$ref, nterms_max = 2, ndraws_pred = 30, seed = 1,
                 verbose = FALSE)
  expect_equal(unname(vs_e$summaries$ref$oscale$mu),
               unname(colMeans(exp(t(r_e$eta) + r_e$sigma^2 / 2))))
  expect_equal(unname(vs_p$summaries$ref$oscale$mu),
               unname(colMeans(t(r_p$eta))))
  for (k in seq_along(vs_e$summaries$sub)) {
    info_k <- paste("size:", k - 1)
    sub_e <- vs_e$summaries$sub[[k]]$oscale
    sub_p <- vs_p$summaries$sub[[k]]$oscale
    expect_equal(sub_e$lppd, sub_p$lppd, info = info_k)
    if (isTRUE(vs_e$full_ref) && k == length(vs_e$summaries$sub)) {
      # The submodel with all terms gets the results of the reference model
      # (see test_full_size_ref.R):
      expect_identical(vs_e$summaries$sub[[k]], vs_e$summaries$ref,
                       info = info_k)
      next
    }
    prj_k <- project(vs_e, nterms = k - 1, ndraws = 30, verbose = FALSE)
    pl_lat_k <- proj_linpred(prj_k, transform = FALSE)$pred
    expect_equal(unname(sub_e$mu),
                 unname(colMeans(exp(pl_lat_k + prj_k$dis^2 / 2))),
                 info = info_k)
  }
  smmry_e <- summary(vs_e, stats = c("elpd", "mse"))$perf_sub
  smmry_p <- summary(vs_p, stats = c("elpd", "mse"))$perf_sub
  expect_equal(smmry_e$elpd, smmry_p$elpd)
  expect_false(isTRUE(all.equal(smmry_e$mse, smmry_p$mse)))
  # Test data (`d_test`):
  withr::local_seed(5303)
  dat_new <- data.frame(x1 = rnorm(20), x2 = rnorm(20))
  dat_new$y <- rlnorm(20, meanlog = 0.5 * dat_new$x1, sdlog = 0.5)
  eta_new <- r_e$ref_predfun(r_e$fit, newdata = dat_new)
  d_test <- list(data = dat_new, offset = rep(0, 20), weights = rep(1, 20),
                 y = rowMeans(eta_new), y_oscale = dat_new$y)
  vs_t <- varsel(r_e$ref, d_test = d_test, nterms_max = 1, ndraws_pred = 30,
                 seed = 1, verbose = FALSE)
  expect_equal(unname(vs_t$summaries$ref$oscale$mu),
               unname(colMeans(exp(t(eta_new) + r_e$sigma^2 / 2))))
  # LOO CV:
  for (vsel in c(FALSE, TRUE)) {
    cvvs_e <- muffle_pareto(cv_varsel(
      r_e$ref, cv_method = "LOO", validate_search = vsel, nterms_max = 2,
      nclusters_pred = 10, seed = 1, verbose = FALSE
    ))
    cvvs_p <- muffle_pareto(cv_varsel(
      r_p$ref, cv_method = "LOO", validate_search = vsel, nterms_max = 2,
      nclusters_pred = 10, seed = 1, verbose = FALSE
    ))
    info_vsel <- paste("validate_search:", vsel)
    expect_equal(cvvs_e$summaries$ref$oscale$lppd,
                 cvvs_p$summaries$ref$oscale$lppd, info = info_vsel)
    expect_all_true_tst(cvvs_e$summaries$ref$oscale$mu >
                          cvvs_p$summaries$ref$oscale$mu, info = info_vsel)
    for (k in seq_along(cvvs_e$summaries$sub)) {
      sub_e <- cvvs_e$summaries$sub[[k]]$oscale
      sub_p <- cvvs_p$summaries$sub[[k]]$oscale
      info_k <- paste(info_vsel, "size:", k - 1)
      expect_equal(sub_e$lppd, sub_p$lppd, info = info_k)
      expect_all_true_tst(sub_e$mu > sub_p$mu, info = info_k)
    }
  }
})

test_that("extend_family() and the predictions check `latent_epred`", {
  expect_error(
    extend_family(binomial(), latent = TRUE, latent_y_unqs = c("0", "1"),
                  latent_epred = function(ilpreds, dis, cl_ref, wdraws_ref) {
                    ilpreds
                  }),
    "Argument `latent_epred` cannot be used if `family$cats` is not `NULL`.",
    fixed = TRUE
  )
  expect_error(
    extend_family(poisson(), latent = TRUE, latent_epred = TRUE),
    "`latent_epred` must be a function or `NULL`, not `TRUE`.", fixed = TRUE
  )
  expect_error(
    extend_family(poisson(), latent = TRUE,
                  latent_epred = function(ilpreds, cl_ref) ilpreds),
    "Please add argument(s) `dis`, `wdraws_ref` to the `latent_epred`",
    fixed = TRUE
  )
  expect_s3_class(
    extend_family(poisson(), latent = TRUE,
                  latent_epred = function(ilpreds, ...) ilpreds),
    "family"
  )
  r_bad <- cre_ref_lnorm(epred = function(ilpreds, dis, cl_ref, wdraws_ref) {
    ilpreds[, -1, drop = FALSE]
  })
  expect_error(predict(r_bad$ref, type = "response"),
               "Unexpected structure for the output of `latent_epred`.",
               fixed = TRUE)
  # Only `NA`s from `latent_epred` (with a finite `latent_ilink` output) give
  # the message of proj_linpred():
  r_na <- cre_ref_lnorm(epred = function(ilpreds, dis, cl_ref, wdraws_ref) {
    ilpreds * NA
  })
  prj_na <- suppressMessages(
    project(r_na$ref, predictor_terms = "x1", ndraws = 30, verbose = FALSE)
  )
  expect_message(
    pl_na <- proj_linpred(prj_na, transform = TRUE),
    "`latent_ilink` (or `latent_epred`) returned only `NA`s", fixed = TRUE
  )
  expect_all_true_tst(is.na(pl_na$pred))
  expect_false(anyNA(pl_na$lpd))
})

## Per-observation data of the response-scale functions --------------------

# A latent reference model of binomial counts with numbers of trials that
# differ between the observations, with fixed draws. The response-scale
# functions get the numbers of trials in `data_oscale` (`latent_oscale_vars`).
# They also get the response, so that `latent_ll_oscale` can check that the
# rows of `data_oscale` belong to the observations of `y_oscale`. The K-fold
# "refits" keep the draws of the full-data fit. `latent_lost` goes to
# extend_family().
cre_ref_trials <- function(latent_lost = NULL) {
  withr::local_seed(5310)
  n <- 40
  S <- 30
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n),
                    ntr = sample(1:20, n, replace = TRUE))
  dat$y <- rbinom(n, dat$ntr, plogis(0.3 + 0.8 * dat$x1))
  fit <- list(beta = rbind(rnorm(S, 0.3, 0.05), rnorm(S, 0.8, 0.05),
                           rnorm(S, 0, 0.05)),
              data = dat)
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) fit$data else newdata
    model.matrix(~ x1 + x2, nd) %*% fit$beta
  }
  ntr_mat <- function(ilpreds, data_oscale) {
    stopifnot(nrow(data_oscale) == ncol(ilpreds))
    matrix(data_oscale$ntr, nrow(ilpreds), ncol(ilpreds), byrow = TRUE)
  }
  # The expected counts:
  ilink <- function(lpreds, cl_ref, wdraws_ref = rep(1, length(cl_ref)),
                    data_oscale) {
    ntr_mat(lpreds, data_oscale) * plogis(lpreds)
  }
  ll <- function(ilpreds, dis, y_oscale, wobs = rep(1, ncol(ilpreds)), cens,
                 cl_ref, wdraws_ref = rep(1, length(cl_ref)), data_oscale) {
    stopifnot(identical(as.numeric(data_oscale$y), as.numeric(y_oscale)))
    ntr <- ntr_mat(ilpreds, data_oscale)
    y_mat <- matrix(y_oscale, nrow(ilpreds), ncol(ilpreds), byrow = TRUE)
    dbinom(y_mat, ntr, ilpreds / ntr, log = TRUE)
  }
  ppd <- function(ilpreds_resamp, dis_resamp,
                  wobs = rep(1, ncol(ilpreds_resamp)), cl_ref,
                  wdraws_ref = rep(1, length(cl_ref)), idxs_prjdraws,
                  data_oscale) {
    ntr <- ntr_mat(ilpreds_resamp, data_oscale)
    matrix(rbinom(length(ilpreds_resamp), ntr, ilpreds_resamp / ntr),
           nrow(ilpreds_resamp))
  }
  init_ref_trials <- function(fit) {
    init_refmodel(
      fit, data = fit$data, formula = y ~ x1 + x2, family = binomial(),
      ref_predfun = ref_predfun, dis = rep(1, S), latent = TRUE,
      latent_ilink = ilink, latent_ll_oscale = ll, latent_ppd_oscale = ppd,
      latent_oscale_vars = ~ ntr + y, latent_lost = latent_lost,
      cvfun = function(folds) {
        lapply(seq_len(max(folds)), function(k) {
          list(beta = fit$beta, data = dat[folds != k, , drop = FALSE])
        })
      },
      cvrefbuilder = function(cvfit) init_ref_trials(cvfit)
    )
  }
  list(ref = init_ref_trials(fit), dat = dat, fit = fit,
       ref_predfun = ref_predfun, eta = ref_predfun(fit))
}

# The response-scale log-likelihood (S x N) and expected counts (S x N) of
# linear predictors `eta` (N x S) for the data `dat`:
ll_trials <- function(eta, dat) {
  p <- plogis(t(eta))
  y_mat <- matrix(dat$y, nrow(p), ncol(p), byrow = TRUE)
  ntr <- matrix(dat$ntr, nrow(p), ncol(p), byrow = TRUE)
  list(ll = dbinom(y_mat, ntr, p, log = TRUE), mu = ntr * p)
}

# The pointwise log posterior predictive density of a log-likelihood matrix
# (S x N) with equally weighted draws:
lppd_trials <- function(ll) {
  log(colMeans(exp(ll)))
}

test_that("extend_family() checks `latent_oscale_vars`", {
  ilink <- function(lpreds, cl_ref, wdraws_ref, data_oscale) lpreds
  expect_error(
    extend_family(poisson(), latent_oscale_vars = ~ ntr),
    "Argument `latent_oscale_vars` can only be used for the latent projection.",
    fixed = TRUE
  )
  msg_formula <- paste("Argument `latent_oscale_vars` needs to be `NULL` or a",
                       "right-hand side formula")
  for (vars in list("ntr", ntr ~ x, ~ ., ~ 1)) {
    expect_error(
      extend_family(poisson(), latent = TRUE, latent_ilink = ilink,
                    latent_oscale_vars = vars),
      msg_formula, fixed = TRUE, info = deparse1(vars)
    )
  }
  # Without a function with an argument `data_oscale` (or `...`):
  expect_error(
    extend_family(poisson(), latent = TRUE, latent_oscale_vars = ~ ntr),
    "Argument `latent_oscale_vars` needs a response-scale function with an",
    fixed = TRUE
  )
  fam <- extend_family(poisson(), latent = TRUE, latent_ilink = ilink,
                       latent_oscale_vars = ~ ntr)
  expect_identical(fam$latent_oscale_vars, ~ ntr)
  ilink_dots <- function(lpreds, cl_ref, wdraws_ref, ...) lpreds
  fam_dots <- extend_family(poisson(), latent = TRUE, latent_ilink = ilink_dots,
                            latent_oscale_vars = ~ ntr)
  expect_identical(fam_dots$latent_oscale_vars, ~ ntr)
  expect_null(extend_family(poisson(), latent = TRUE)$latent_oscale_vars)
})

test_that("latent_oscale_data() evaluates the variables in the data", {
  dat <- data.frame(ntr = c(3, 1, 7), a = c(1, 2, 3), b = c(5, 6, 7))
  d <- latent_oscale_data(list(latent_oscale_vars = ~ ntr + I(2 * ntr)), dat)
  expect_identical(names(d), c("ntr", "I(2 * ntr)"))
  expect_identical(d$ntr, c(3, 1, 7))
  expect_equal(d[["I(2 * ntr)"]], c(6, 2, 14), ignore_attr = TRUE)
  # The variables of an interaction and of offset() (not the terms):
  d_ab <- latent_oscale_data(
    list(latent_oscale_vars = ~ a * b + offset(ntr)), dat
  )
  expect_identical(names(d_ab), c("a", "b", "offset(ntr)"))
  expect_identical(d_ab$b, c(5, 6, 7))
  expect_identical(d_ab[["offset(ntr)"]], c(3, 1, 7))
  # A variable of the formula environment with one value is repeated for all
  # observations:
  fam_c <- list(latent_oscale_vars = local({
    ntr_const <- 4
    ~ ntr + ntr_const
  }))
  expect_identical(latent_oscale_data(fam_c, dat)$ntr_const, c(4, 4, 4))
  # Without `latent_oscale_vars`, `data` is not evaluated:
  expect_null(latent_oscale_data(list(), stop("not evaluated")))
  expect_error(
    latent_oscale_data(list(latent_oscale_vars = ~ nmiss), dat),
    "Could not evaluate the variable `nmiss` of `latent_oscale_vars`",
    fixed = TRUE
  )
  expect_error(latent_oscale_data(list(latent_oscale_vars = ~ c(1, 2)), dat),
               "has 2 values for 3 observations", fixed = TRUE)
})

test_that(paste(
  "call_oscale() and latent_epred_apply() pass `data_oscale` only to",
  "functions with argument `data_oscale` or `...`"
), {
  d <- data.frame(ntr = c(2, 4))
  f_plain <- function(x) x
  f_arg <- function(x, data_oscale) x * data_oscale$ntr
  f_dots <- function(x, ...) x * list(...)$data_oscale$ntr
  expect_identical(call_oscale(f_plain, c(1, 1), data_oscale = d), c(1, 1))
  expect_identical(call_oscale(f_arg, c(1, 1), data_oscale = d), c(2, 4))
  expect_identical(call_oscale(f_dots, c(1, 1), data_oscale = d), c(2, 4))
  expect_identical(call_oscale(f_plain, c(1, 1)), c(1, 1))
  # `latent_epred` with `data_oscale` (S x N = 1 x 2):
  fam <- list(latent_epred = function(ilpreds, dis, cl_ref, wdraws_ref,
                                      data_oscale) {
    ilpreds * matrix(data_oscale$ntr, nrow(ilpreds), 2, byrow = TRUE)
  })
  expect_identical(
    latent_epred_apply(fam, matrix(c(0.5, 0.25), 1), dis = 1, cl_ref = 1,
                       data_oscale = d),
    matrix(c(1, 1), 1)
  )
})

test_that(paste(
  "`latent_oscale_vars` gives the response-scale functions the data of the",
  "observations: predict.refmodel(), proj_linpred(), proj_predict()"
), {
  # (without the lost signal, for the comparison with ll_trials())
  r_t <- cre_ref_trials(latent_lost = "none")
  dat <- r_t$dat
  ref_oscale <- ll_trials(r_t$eta, dat)
  # predict.refmodel():
  expect_equal(unname(predict(r_t$ref, type = "response")),
               unname(colMeans(ref_oscale$mu)))
  expect_equal(unname(predict(r_t$ref, ynew = dat$y)),
               unname(lppd_trials(ref_oscale$ll)))
  # proj_linpred(), with the training data and with `newdata` in another
  # order:
  prj <- project(r_t$ref, predictor_terms = "x1", ndraws = 30,
                 verbose = FALSE)
  pl_lat <- proj_linpred(prj, transform = FALSE)$pred
  pl <- proj_linpred(prj, transform = TRUE)
  sub_oscale <- ll_trials(t(pl_lat), dat)
  expect_equal(unname(pl$pred), unname(sub_oscale$mu))
  expect_equal(unname(pl$lpd), unname(sub_oscale$ll))
  idx <- c(7, 2, 15)
  pl_nd <- proj_linpred(prj, newdata = dat[idx, ], transform = TRUE)
  expect_equal(unname(pl_nd$pred), unname(sub_oscale$mu[, idx]))
  expect_equal(unname(pl_nd$lpd), unname(sub_oscale$ll[, idx]))
  # The latent scale does not need the variables of `latent_oscale_vars`:
  nd_lat <- dat[idx, c("x1", "x2")]
  expect_equal(unname(proj_linpred(prj, newdata = nd_lat)$pred),
               unname(pl_lat[, idx]))
  expect_equal(unname(predict(r_t$ref, newdata = nd_lat, type = "link")),
               unname(rowMeans(r_t$eta[idx, ])))
  # proj_predict(): counts between 0 and the number of trials:
  pp <- proj_predict(prj, newdata = dat[idx, ], nresample_clusters = 50,
                     .seed = 1)
  ntr_pp <- matrix(dat$ntr[idx], nrow(pp), ncol(pp), byrow = TRUE)
  expect_all_true_tst(pp >= 0 & pp <= ntr_pp)
})

test_that(paste(
  "`latent_oscale_vars` gives the response-scale functions the data of the",
  "observations: varsel() (also with `d_test`) and cv_varsel() with LOO and",
  "K-fold CV"
), {
  skip_on_cran()
  # (with the lost signal of the submodels: the response-scale functions get
  # the observations in stacked calls, see lost_ll_integrate())
  r_t <- cre_ref_trials()
  dat <- r_t$dat
  ref_oscale <- ll_trials(r_t$eta, dat)
  vs <- varsel(r_t$ref, nterms_max = 2, ndraws_pred = 30, seed = 1,
               verbose = FALSE)
  expect_equal(unname(vs$summaries$ref$oscale$mu),
               unname(colMeans(ref_oscale$mu)))
  expect_equal(unname(vs$summaries$ref$oscale$lppd),
               unname(lppd_trials(ref_oscale$ll)))
  for (k in seq_along(vs$summaries$sub)) {
    expect_true(all(is.finite(vs$summaries$sub[[k]]$oscale$lppd)),
                info = paste("size:", k - 1))
  }
  # Test data (`d_test`) with other numbers of trials:
  withr::local_seed(5311)
  dat_new <- data.frame(x1 = rnorm(20), x2 = rnorm(20),
                        ntr = sample(21:30, 20, replace = TRUE))
  dat_new$y <- rbinom(20, dat_new$ntr, plogis(0.3 + 0.8 * dat_new$x1))
  eta_new <- r_t$ref_predfun(r_t$fit, newdata = dat_new)
  d_test <- list(data = dat_new, offset = rep(0, 20), weights = rep(1, 20),
                 y = rowMeans(eta_new), y_oscale = dat_new$y)
  vs_t <- varsel(r_t$ref, d_test = d_test, nterms_max = 1, ndraws_pred = 30,
                 seed = 1, verbose = FALSE)
  new_oscale <- ll_trials(eta_new, dat_new)
  expect_equal(unname(vs_t$summaries$ref$oscale$mu),
               unname(colMeans(new_oscale$mu)))
  expect_equal(unname(vs_t$summaries$ref$oscale$lppd),
               unname(lppd_trials(new_oscale$ll)))
  # LOO CV, also with subsampling (`nloo`, which needs `validate_search =
  # TRUE`), and K-fold CV; `latent_ll_oscale` stops if the rows of
  # `data_oscale` do not belong to the observations:
  cv_args <- list(
    list(cv_method = "LOO", validate_search = FALSE),
    list(cv_method = "LOO", validate_search = TRUE),
    list(cv_method = "LOO", validate_search = TRUE, nloo = 15),
    list(cv_method = "kfold", K = 2, validate_search = FALSE),
    list(cv_method = "kfold", K = 2, validate_search = TRUE)
  )
  for (args_j in cv_args) {
    info_cv <- paste(names(args_j), args_j, sep = " = ", collapse = ", ")
    cvvs <- muffle_pareto(do.call(cv_varsel, c(
      list(r_t$ref, nterms_max = 2, nclusters_pred = 10, seed = 1,
           verbose = FALSE),
      args_j
    )))
    expect_true(all(is.finite(cvvs$summaries$ref$oscale$lppd)),
                info = info_cv)
    expect_true(all(is.finite(cvvs$summaries$ref$oscale$mu)),
                info = info_cv)
    smmry <- summary(cvvs, stats = "elpd")$perf_sub
    expect_true(all(is.finite(smmry$elpd)), info = info_cv)
  }
})

test_that(paste(
  "The integral over the lost signal uses the numbers of trials of the",
  "observations, also for `newdata` with other numbers of trials"
), {
  skip_on_cran()
  r_t <- cre_ref_trials(latent_lost = "draws")
  # The empty submodel loses the signal of `x1`. Then the likelihood of the
  # observations with many trials is narrow, and the adaptive passes of
  # lost_ll_integrate() get only these observations (not the ones with 1
  # trial):
  prj <- project(r_t$ref, predictor_terms = character(), ndraws = 30,
                 verbose = FALSE)
  expect_true(all(prj$lost_sd > 0.3))
  withr::local_seed(5312)
  dat_new <- data.frame(x1 = rnorm(5), x2 = rnorm(5),
                        ntr = sample(21:30, 5, replace = TRUE))
  dat_new$y <- rbinom(5, dat_new$ntr, plogis(0.3 + 0.8 * dat_new$x1))
  dat_1 <- data.frame(x1 = c(-0.5, 0.4), x2 = c(0.2, -1), ntr = 1, y = c(0, 1))
  nd <- rbind(r_t$dat[c(7, 2, 15), ], dat_1[1, ], dat_new, dat_1[2, ])
  lp <- proj_linpred(prj, newdata = nd[c("x1", "x2")], transform = FALSE)$pred
  pl <- proj_linpred(prj, newdata = nd, transform = TRUE)
  # The integrals over e ~ N(0, 1) with integrate():
  int_e <- function(f) {
    integrate(function(e) f(e) * dnorm(e), -Inf, Inf, rel.tol = 1e-10)$value
  }
  ll_int <- mu_int <- matrix(NA_real_, nrow(lp), ncol(lp))
  for (s in seq_len(nrow(lp))) {
    for (i in seq_len(ncol(lp))) {
      p_e <- function(e) plogis(lp[s, i] + prj$lost_sd[s] * e)
      ll_int[s, i] <- log(int_e(function(e) dbinom(nd$y[i], nd$ntr[i], p_e(e))))
      mu_int[s, i] <- nd$ntr[i] * int_e(p_e)
    }
  }
  expect_equal(unname(pl$lpd), ll_int, tolerance = 1e-6)
  expect_equal(unname(pl$pred), mu_int, tolerance = 1e-6)
  # proj_predict(): counts between 0 and the number of trials:
  pp <- proj_predict(prj, newdata = nd, nresample_clusters = 50, .seed = 1)
  ntr_pp <- matrix(nd$ntr, nrow(pp), ncol(pp), byrow = TRUE)
  expect_all_true_tst(pp >= 0 & pp <= ntr_pp)
})

## Binomial trials with the default response-scale functions ---------------

test_that(paste(
  "the default binomial response-scale functions use the numbers of trials",
  "of `latent_oscale_vars`"
), {
  fam <- extend_family(binomial(), latent = TRUE, latent_oscale_vars = ~ ntr)
  expect_identical(fam$latent_oscale_vars, ~ ntr)
  expect_identical(fam$latent_ll_oscale, latent_ll_oscale_binom_nocats)
  expect_identical(fam$latent_epred, latent_epred_binom_trials)
  ilpreds <- matrix(c(0.2, 0.3, 0.5, 0.6, 0.9, 0.7), nrow = 2)
  d <- data.frame(ntr = c(1, 4, 10))
  y <- c(1, 3, 0)
  y_mat <- matrix(y, 2, 3, byrow = TRUE)
  ntr_mat <- matrix(d$ntr, 2, 3, byrow = TRUE)
  ll <- call_oscale(fam$latent_ll_oscale, ilpreds, dis = c(1.6, 1.6),
                    y_oscale = y, cens = NULL, cl_ref = 1:2, data_oscale = d)
  expect_equal(ll, dbinom(y_mat, ntr_mat, ilpreds, log = TRUE))
  expect_identical(
    latent_epred_apply(fam, ilpreds, dis = c(1.6, 1.6), cl_ref = 1:2,
                       data_oscale = d),
    ntr_mat * ilpreds
  )
  withr::local_seed(5320)
  ilp_pp <- matrix(rep(c(0.2, 0.5, 0.9), each = 200), nrow = 200)
  pp <- call_oscale(fam$latent_ppd_oscale, ilp_pp, dis_resamp = rep(1.6, 200),
                    cl_ref = 1:2, idxs_prjdraws = seq_len(200),
                    data_oscale = data.frame(ntr = c(0, 4, 10)))
  expect_identical(dim(pp), dim(ilp_pp))
  expect_true(all(pp[, 1] == 0))
  expect_true(all(pp[, 2] %in% 0:4) && all(pp[, 3] %in% 0:10))
  expect_gt(mean(pp[, 3]), 8)
  # Without `data_oscale`, one trial: the log likelihood of the Bernoulli
  # distribution, as before the numbers of trials:
  y_01 <- c(1, 0, 1)
  y01_mat <- matrix(y_01, 2, 3, byrow = TRUE)
  expect_identical(
    latent_ll_oscale_binom_nocats(ilpreds, y_oscale = y_01, cens = NULL,
                                  cl_ref = 1:2),
    y01_mat * log(ilpreds) + (1 - y01_mat) * log(1 - ilpreds)
  )
  expect_null(extend_family(binomial(), latent = TRUE)$latent_epred)
  # Invalid numbers of trials:
  expect_error(
    call_oscale(fam$latent_ll_oscale, ilpreds, y_oscale = y, cens = NULL,
                cl_ref = 1:2, data_oscale = data.frame(ntr = c(1, -4, 10))),
    "must be non-negative whole numbers", fixed = TRUE
  )
  # The default functions need exactly one variable:
  expect_error(
    extend_family(binomial(), latent = TRUE, latent_oscale_vars = ~ ntr + z),
    "`latent_oscale_vars`, which then needs exactly one variable",
    fixed = TRUE
  )
  # Custom functions can use more variables. With a custom `latent_ilink`,
  # there is no default `latent_epred`:
  ilink <- function(lpreds, cl_ref, wdraws_ref = rep(1, length(cl_ref)),
                    data_oscale) {
    plogis(lpreds)
  }
  ll_usr <- function(ilpreds, dis, y_oscale, wobs = rep(1, ncol(ilpreds)),
                     cens, cl_ref, wdraws_ref = rep(1, length(cl_ref)),
                     data_oscale) {
    ilpreds
  }
  ppd_usr <- function(ilpreds_resamp, dis_resamp,
                      wobs = rep(1, ncol(ilpreds_resamp)), cl_ref,
                      wdraws_ref = rep(1, length(cl_ref)), idxs_prjdraws,
                      data_oscale) {
    ilpreds_resamp
  }
  fam_usr <- extend_family(binomial(), latent = TRUE, latent_ilink = ilink,
                           latent_ll_oscale = ll_usr,
                           latent_ppd_oscale = ppd_usr,
                           latent_oscale_vars = ~ ntr + z)
  expect_null(fam_usr$latent_epred)
  fam_ilink <- extend_family(binomial(), latent = TRUE, latent_ilink = ilink,
                             latent_oscale_vars = ~ ntr)
  expect_null(fam_ilink$latent_epred)
})

# A latent reference model of binomial counts (fixed draws) with a 2-column
# response (`two_col = TRUE`) or with the numbers of trials in
# `latent_oscale_vars`, and the default response-scale functions:
cre_ref_binom_dflt <- function(two_col, dat = NULL, latent_lost = "none") {
  withr::local_seed(5321)
  n <- 40
  S <- 30
  if (is.null(dat)) {
    dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n),
                      ntr = sample(1:20, n, replace = TRUE))
    dat$y <- rbinom(n, dat$ntr, plogis(0.3 + 0.8 * dat$x1))
    dat$f <- dat$ntr - dat$y
  }
  fit <- list(beta = rbind(rnorm(S, 0.3, 0.05), rnorm(S, 0.8, 0.05),
                           rnorm(S, 0, 0.05)))
  ref_predfun <- function(fit, newdata = NULL) {
    model.matrix(~ x1 + x2, newdata %||% dat) %*% fit$beta
  }
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  args <- list(fit, data = dat, family = binomial(),
               ref_predfun = ref_predfun, dis = rep(1, S), latent = TRUE,
               latent_lost = latent_lost)
  if (two_col) {
    args <- c(args, list(formula = cbind(y, f) ~ x1 + x2))
  } else {
    args <- c(args, list(formula = y ~ x1 + x2, latent_oscale_vars = ~ ntr))
  }
  list(ref = do.call(init_refmodel, args), dat = dat,
       eta = ref_predfun(fit))
}

test_that(paste(
  "init_refmodel() with a 2-column binomial response in the latent",
  "projection uses the numbers of trials"
), {
  r_2c <- cre_ref_binom_dflt(two_col = TRUE)
  r_v <- cre_ref_binom_dflt(two_col = FALSE)
  dat <- r_2c$dat
  expect_identical(r_2c$ref$wobs, rep(1, nrow(dat)))
  expect_identical(r_2c$ref$y_oscale, dat$y)
  expect_identical(deparse1(r_2c$ref$family$latent_oscale_vars),
                   "~I((y) + (f))")
  expect_identical(r_2c$ref$family$latent_epred, latent_epred_binom_trials)
  ref_oscale <- ll_trials(r_2c$eta, dat)
  for (r in list(r_2c, r_v)) {
    expect_equal(unname(predict(r$ref, type = "response")),
                 unname(colMeans(ref_oscale$mu)))
    expect_equal(unname(predict(r$ref, ynew = dat$y)),
                 unname(lppd_trials(ref_oscale$ll)))
    prj <- project(r$ref, predictor_terms = "x1", ndraws = 30,
                   verbose = FALSE)
    pl_lat <- proj_linpred(prj, transform = FALSE)$pred
    pl <- proj_linpred(prj, transform = TRUE)
    sub_oscale <- ll_trials(t(pl_lat), dat)
    expect_equal(unname(pl$pred), unname(sub_oscale$mu))
    expect_equal(unname(pl$lpd), unname(sub_oscale$ll))
    pp <- proj_predict(prj, nresample_clusters = 50, .seed = 1)
    ntr_pp <- matrix(dat$ntr, nrow(pp), ncol(pp), byrow = TRUE)
    expect_all_true_tst(pp >= 0 & pp <= ntr_pp)
  }
  # `newdata` needs the response columns on response scale, not on the latent
  # scale:
  prj_2c <- project(r_2c$ref, predictor_terms = "x1", ndraws = 30,
                    verbose = FALSE)
  expect_error(proj_linpred(prj_2c, newdata = dat[c("x1", "x2")],
                            transform = TRUE),
               "of `latent_oscale_vars` in the data", fixed = TRUE)
  expect_no_error(proj_linpred(prj_2c, newdata = dat[c("x1", "x2")]))
  # `latent_oscale_vars` together with a 2-column response:
  expect_error(
    init_refmodel(list(), data = dat, formula = cbind(y, f) ~ x1 + x2,
                  family = binomial(), ref_predfun = function(...) NULL,
                  latent = TRUE, latent_oscale_vars = ~ ntr),
    "Do not supply argument `latent_oscale_vars`", fixed = TRUE
  )
})

test_that(paste(
  "the latent binomial projection with the default response-scale",
  "functions checks the numbers of successes"
), {
  dat <- cre_ref_binom_dflt(two_col = FALSE)$dat
  msg <- "must be numbers of successes between 0 and the numbers of trials"
  dat_bad <- dat
  dat_bad$y[3] <- dat_bad$ntr[3] + 1
  dat_bad$f <- dat_bad$ntr - dat_bad$y
  for (two_col in c(FALSE, TRUE)) {
    expect_error(cre_ref_binom_dflt(two_col = two_col, dat = dat_bad), msg,
                 fixed = TRUE, info = two_col)
  }
  # A negative number of failures can give a negative number of trials:
  dat_neg <- dat
  dat_neg$f[3] <- -dat_neg$y[3] - 1
  expect_error(cre_ref_binom_dflt(two_col = TRUE, dat = dat_neg),
               "must be non-negative whole numbers", fixed = TRUE)
  # Without `latent_oscale_vars`, one trial per observation:
  dat_1 <- dat
  dat_1$y <- as.numeric(dat$y > 0)
  dat_1$y[1] <- 2
  expect_error(
    suppressWarnings(init_refmodel(
      list(beta = matrix(0, 3, 5)), data = dat_1, formula = y ~ x1 + x2,
      family = binomial(), latent = TRUE, dis = rep(1, 5),
      ref_predfun = function(fit, newdata = NULL) {
        model.matrix(~ x1 + x2, newdata %||% dat_1) %*% fit$beta
      }
    )),
    msg, fixed = TRUE
  )
})

test_that(paste(
  "varsel() and cv_varsel() with LOO work for the latent binomial projection",
  "with a 2-column response; `acc`, `pctcorr` and `auc` give an error"
), {
  skip_on_cran()
  r_2c <- cre_ref_binom_dflt(two_col = TRUE, latent_lost = NULL)
  vs <- varsel(r_2c$ref, nterms_max = 2, ndraws_pred = 30, seed = 1,
               verbose = FALSE)
  expect_true(all(is.finite(summary(vs, stats = "elpd")$perf_sub$elpd)))
  cvvs <- muffle_pareto(cv_varsel(r_2c$ref, nterms_max = 2,
                                  nclusters_pred = 10, seed = 1,
                                  validate_search = FALSE, verbose = FALSE))
  smmry <- summary(cvvs, stats = c("elpd", "mse"))$perf_sub
  expect_true(all(is.finite(smmry$elpd)) && all(is.finite(smmry$mse)))
  for (stat in c("acc", "pctcorr", "auc")) {
    expect_error(summary(vs, stats = stat),
                 "binomial family with `latent_oscale_vars`", fixed = TRUE,
                 info = stat)
  }
})

test_that(paste(
  "the integral over the lost signal uses the numbers of trials of a",
  "2-column binomial response with the default response-scale functions"
), {
  skip_on_cran()
  r_2c <- cre_ref_binom_dflt(two_col = TRUE, latent_lost = "draws")
  dat <- r_2c$dat
  prj <- project(r_2c$ref, predictor_terms = character(), ndraws = 30,
                 verbose = FALSE)
  expect_true(all(prj$lost_sd > 0.3))
  nd <- dat[c(7, 2, 15, 30), ]
  lp <- proj_linpred(prj, newdata = nd[c("x1", "x2")], transform = FALSE)$pred
  pl <- proj_linpred(prj, newdata = nd, transform = TRUE)
  int_e <- function(f) {
    integrate(function(e) f(e) * dnorm(e), -Inf, Inf, rel.tol = 1e-10)$value
  }
  ll_int <- mu_int <- matrix(NA_real_, nrow(lp), ncol(lp))
  for (s in seq_len(nrow(lp))) {
    for (i in seq_len(ncol(lp))) {
      p_e <- function(e) plogis(lp[s, i] + prj$lost_sd[s] * e)
      ll_int[s, i] <- log(int_e(function(e) dbinom(nd$y[i], nd$ntr[i], p_e(e))))
      mu_int[s, i] <- nd$ntr[i] * int_e(p_e)
    }
  }
  expect_equal(unname(pl$lpd), ll_int, tolerance = 1e-6)
  expect_equal(unname(pl$pred), mu_int, tolerance = 1e-6)
})

test_that(paste(
  "get_refmodel.stanreg() with a 2-column binomial response and",
  "`latent = TRUE` uses the numbers of trials"
), {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  # (The default test setups have no rstanarm binomial fit. The call holds the
  # values, because the K-fold refits of rstanarm evaluate it again.)
  fit <- suppressWarnings(do.call(rstanarm::stan_glm, list(
    formula = cbind(y_glm_binom, wobs_col - y_glm_binom) ~ xco.1 + xco.2 +
      xco.3,
    family = f_binom, data = dat, chains = chains_tst, seed = seed_fit,
    iter = iter_tst, refresh = 0
  )))
  ref_trad <- get_refmodel(fit)
  ref_lat <- get_refmodel(fit, latent = TRUE)
  expect_identical(ref_lat$wobs, rep(1, nrow(dat)))
  expect_equal(ref_lat$y_oscale, dat$y_glm_binom, ignore_attr = TRUE)
  expect_identical(all.vars(ref_lat$family$latent_oscale_vars),
                   c("y_glm_binom", "wobs_col"))
  expect_equal(predict(ref_lat, type = "response"),
               dat$wobs_col * predict(ref_trad, type = "response"))
  expect_error(get_refmodel(fit, latent = TRUE, latent_oscale_vars = ~ a),
               "Do not supply argument `latent_oscale_vars`", fixed = TRUE)
  # K-fold CV: the default `cvrefbuilder` builds the fold-wise reference model
  # objects with the numbers of trials, too:
  cvvs <- suppressWarnings(cv_varsel(
    ref_lat, cv_method = "kfold", K = 2, nterms_max = 1, nclusters_pred = 5,
    validate_search = FALSE, seed = 1, verbose = FALSE
  ))
  expect_true(all(is.finite(summary(cvvs, stats = "elpd")$perf_sub$elpd)))
})
