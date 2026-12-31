test_that("extend_family() works for the traditional projection", {
  fam_nms_tst <- c("gauss", "binom", "poiss")
  ### TODO: Also test other families extensible by projpred:
  # fam_nms_tst <- c(fam_nms_tst, "Gamma", "Student_t")
  ###
  fam_nms_tst <- setNames(nm = fam_nms_tst)
  for (fam_nm in fam_nms_tst) {
    fam_orig_crr <- get(paste0("f_", fam_nm))
    extfam_crr <- extend_family(fam_orig_crr)
    extfam_tester(extfam = extfam_crr,
                  fam_orig = fam_orig_crr,
                  info_str = fam_nm)
  }
})

test_that("extend_family() works for the augmented-data projection", {
  fam_nms_tst <- c("binom_augdat", "cumul_augdat_rstanarm")
  # For families brms::categorical(), brms::cumulative(), brms::cratio(),
  # brms::sratio(), and brms::acat(), extend_family() can't be tested easily
  # without receiving such a family from a `brmsfit`, so skip them here (they
  # are tested by refmodel_tester() in `test_refmodel.R` anyway).
  fam_nms_tst <- setNames(nm = fam_nms_tst)
  for (fam_nm in fam_nms_tst) {
    if (fam_nm == "binom_augdat") {
      fam_orig_crr <- binomial()
      extfam_crr <- extend_family(fam_orig_crr,
                                  augdat_y_unqs = c("0", "1"),
                                  augdat_link = augdat_link_binom,
                                  augdat_ilink = augdat_ilink_binom)
    } else if (fam_nm == "cumul_augdat_rstanarm") {
      fam_orig_crr <- get_f_cumul()
      extfam_crr <- extend_family(fam_orig_crr,
                                  augdat_y_unqs = paste0("resplvl", 1:3),
                                  augdat_link = augdat_link_cumul,
                                  augdat_ilink = augdat_ilink_cumul,
                                  augdat_args_link = list(link = "logit"),
                                  augdat_args_ilink = list(link = "logit"))
    }
    extfam_tester(extfam = extfam_crr,
                  fam_orig = fam_orig_crr,
                  augdat_expected = TRUE,
                  info_str = fam_nm)
  }
})

test_that("extend_family() works for the latent projection", {
  fam_nms_tst <- c("binom_latent", "cumul_latent_rstanarm")
  # For family brms::cumulative(), extend_family() can't be tested easily
  # without receiving such a family from a `brmsfit`, so skip it here (it is
  # tested by refmodel_tester() in `test_refmodel.R` anyway).
  fam_nms_tst <- setNames(nm = fam_nms_tst)
  ilink_dummy <- identity
  for (fam_nm in fam_nms_tst) {
    if (fam_nm == "binom_latent") {
      extfam_crr <- extend_family(
        binomial(),
        latent = TRUE,
        # latent_y_unqs = c("0", "1"),
        latent_ilink = ilink_dummy,
        latent_ll_oscale = latent_ll_oscale_binom_nocats,
        latent_ppd_oscale = latent_ppd_oscale_binom_nocats
      )
    } else if (fam_nm == "cumul_latent_rstanarm") {
      extfam_crr <- extend_family(get_f_cumul(),
                                  latent = TRUE,
                                  latent_y_unqs = paste0("resplvl", 1:3),
                                  latent_ilink = ilink_dummy,
                                  latent_ll_oscale = latent_ll_oscale_cats,
                                  latent_ppd_oscale = latent_ppd_oscale_cats)
    }
    extfam_tester(extfam = extfam_crr,
                  fam_orig = gaussian(),
                  latent_expected = TRUE,
                  info_str = fam_nm)
  }
})

test_that(paste(
  "the latent projection stops for brms families with several linear",
  "predictors"
), {
  skip_on_cran()
  skip_if_not_installed("brms")
  msg_categ <- paste("support the latent projection for the brms family",
                     "`categorical()`")
  expect_error(extend_family(brms::categorical(), latent = TRUE), msg_categ,
               fixed = TRUE)
  for (latent in c(FALSE, TRUE)) {
    expect_error(extend_family(brms::multinomial(), latent = latent),
                 "does not support the brms family `multinomial()`",
                 fixed = TRUE, info = paste("latent:", latent))
  }
  tstsetups <- grep("^brms\\.(glm|glmm)\\.categ\\.", names(args_fit),
                    value = TRUE)
  for (tstsetup in tstsetups) {
    expect_error(get_refmodel(get_fit(tstsetup), latent = TRUE), msg_categ,
                 fixed = TRUE, info = tstsetup)
  }
})

test_that(paste(
  "the error for a family without traditional projection names the",
  "projections that support the family"
), {
  # The error message with each whitespace run (including line breaks) made a
  # single space:
  err_msg <- function(expr, info = NULL) {
    err <- expect_error(expr, info = info)
    return(gsub("\\s+", " ", conditionMessage(err)))
  }
  fam_tst <- function(fam_nm) {
    structure(list(family = fam_nm, link = "log", linkinv = exp),
              class = "family")
  }
  msg_latent_only <- function(fam_nm) {
    paste0("Family '", fam_nm, "' is supported only by the latent ",
           "projection. Use `latent = TRUE`.")
  }
  msg_generic <- function(fam_nm) {
    paste0("Family '", fam_nm, "' is not supported by the traditional ",
           "projection. The latent projection (`latent = TRUE`) can work; ",
           "see the vignette \"Latent projection predictive feature ",
           "selection\".")
  }
  augdat_txt <- paste("the augmented-data projection (arguments",
                      "`augdat_link` and `augdat_ilink`).")
  for (fam_nm in c("weibull", "student", "Beta")) {
    expect_identical(err_msg(extend_family(fam_tst(fam_nm)), info = fam_nm),
                     msg_latent_only(fam_nm), info = fam_nm)
  }
  for (fam_nm in c("lognormal", "sratio", "cratio", "acat")) {
    expect_identical(err_msg(extend_family(fam_tst(fam_nm)), info = fam_nm),
                     msg_generic(fam_nm), info = fam_nm)
  }
  expect_identical(err_msg(extend_family(quasipoisson())),
                   msg_generic("quasipoisson"))
  # One of the two `augdat_*` functions is not enough:
  for (fam_nm in c("cumulative", "cumulative_rstanarm")) {
    expect_identical(
      err_msg(extend_family(fam_tst(fam_nm), augdat_link = identity),
              info = fam_nm),
      paste0("Family '", fam_nm, "' is supported only by the latent ",
             "projection (`latent = TRUE`) and ", augdat_txt),
      info = fam_nm
    )
  }
  expect_identical(
    err_msg(extend_family(fam_tst("categorical"))),
    paste("Family 'categorical' is supported only by", augdat_txt)
  )
  # A family that gets its canonical name before the check does not stop:
  expect_no_error(extend_family(fam_tst("neg_binomial_2")))
  for (fam in list(fam_tst("weibull"), quasipoisson())) {
    extfam <- suppressMessages(extend_family(fam, latent = TRUE))
    expect_identical(extfam$family, "gaussian", info = fam$family)
    expect_identical(extfam$family_oscale, fam$family, info = fam$family)
  }
  skip_if_not_installed("brms")
  expect_identical(err_msg(extend_family(brms::weibull())),
                   msg_latent_only("weibull"))
})

test_that("wrap_msg() wraps to the console width and keeps code spans whole", {
  withr::local_options(width = 30)
  txt <- "aaaa bbbb cccc dddd `x = 1` eeee"
  # Without the protection of code spans, strwrap() splits `x = 1`:
  expect_false(any(grepl("`x = 1`", strwrap(txt), fixed = TRUE)))
  lines <- strsplit(wrap_msg(txt), "\n", fixed = TRUE)[[1]]
  expect_identical(lines, c("aaaa bbbb cccc dddd", "`x = 1` eeee"))
  # With `first_offset`, the first line leaves room for the prefix:
  lines <- strsplit(wrap_msg(txt, first_offset = 12), "\n", fixed = TRUE)[[1]]
  expect_identical(lines, c("aaaa bbbb cccc", "dddd `x = 1` eeee"))
  expect_identical(wrap_msg(""), "")
})

test_that(paste(
  "extend_family() with `latent = TRUE` gives the `latent_ilink` message only",
  "for families whose `linkinv` does not give the mean"
), {
  fam_tst <- function(fam_nm, link, linkinv) {
    structure(list(family = fam_nm, link = link, linkinv = linkinv),
              class = "family")
  }
  fams_mean <- list(
    neg_binomial_2 = fam_tst("neg_binomial_2", "log", exp),
    negbinomial = fam_tst("negbinomial", "log", exp),
    Gamma = Gamma(link = "log"),
    weibull = fam_tst("weibull", "log", exp)
  )
  for (fam_nm in names(fams_mean)) {
    expect_no_message(
      extend_family(fams_mean[[fam_nm]], latent = TRUE),
      message = "latent_ilink"
    )
  }
  expect_message(
    extend_family(fam_tst("lognormal", "identity", identity), latent = TRUE),
    "latent_ilink",
    info = "lognormal"
  )
})

test_that(paste(
  "the functions of extend_family() do not keep the environment of the",
  "caller through arguments that extend_family() does not use"
), {
  # (`augdat_args_link` is not used in the latent projection, and an argument
  # in `...` is not used at all)
  fam_from_frame <- function(n_big, dots = FALSE) {
    big_obj <- numeric(n_big)
    args_link <- list()
    suppressMessages(if (dots) {
      # (extend_family() warns about the argument in `...`.)
      withCallingHandlers(
        extend_family(binomial(), latent = TRUE, unused_arg = args_link),
        warning = function(w) {
          if (grepl("ignores `unused_arg`", conditionMessage(w),
                    fixed = TRUE)) {
            invokeRestart("muffleWarning")
          }
        }
      )
    } else {
      extend_family(binomial(), latent = TRUE, augdat_args_link = args_link)
    })
  }
  # A large object in the frame of the caller (8 MB) does not make the family
  # larger:
  for (dots in c(FALSE, TRUE)) {
    size_big <- length(serialize(fam_from_frame(1e6, dots), NULL))
    size_small <- length(serialize(fam_from_frame(1, dots), NULL))
    expect_lt(size_big - size_small, 1e5, label = paste("dots:", dots))
  }
})
