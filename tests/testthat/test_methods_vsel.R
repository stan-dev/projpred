# Common tests ------------------------------------------------------------

test_that("invalid `object` fails", {
  objs_invalid <- nlist(
    NULL,
    some_numbers = 1:3,
    some_letters = head(letters, 17)
  )
  if (length(args_fit)) {
    objs_invalid <- c(
      objs_invalid,
      nlist(NULL,
            fit = get_fit(names(args_fit)[1]),
            refmod = get_ref(names(args_ref)[1]))
    )
  }
  if (run_prj) {
    objs_invalid <- c(
      objs_invalid,
      list(prj = get_prj(kept_tst("prj", names(args_prj), 1)))
    )
  }
  if (run_vs) {
    objs_invalid <- c(objs_invalid, list(
      prj_vs = get_prj_vs(kept_tst("prj_vs", names(args_prj_vs), 1))
    ))
  }
  if (run_cvvs) {
    objs_invalid <- c(objs_invalid, list(
      prj_cvvs = get_prj_cvvs(kept_tst("prj_cvvs", names(args_prj_cvvs), 1))
    ))
  }
  for (obj_nm in names(objs_invalid)) {
    for (vsel_fun in vsel_funs) {
      expect_error(get(vsel_fun, mode = "function")(objs_invalid[[obj_nm]]),
                   "is not a variable selection object",
                   info = paste(obj_nm, vsel_fun, sep = "__"))
    }
  }
})

test_that("invalid `stats` fails", {
  skip_if_not(run_vs)
  tstsetup <- kept_tst("vs", grep("\\.gauss\\.", names(args_vs), value = TRUE),
                       1)
  stats_invalid <- nlist(NULL, NA, "zzz", "acc", "auc")
  err_expected <- as.list(c(
    "must be a character vector.*, not `NULL`",
    "must be a character vector.*, not `NA`",
    "must be one of",
    rep("available only for the binomial family", 2)
  ))
  names(err_expected) <- names(stats_invalid)
  for (stat_nm in names(stats_invalid)) {
    for (vsel_fun in vsel_funs) {
      expect_error(
        get(vsel_fun, mode = "function")(get_vs(tstsetup),
                                         stat = stats_invalid[[stat_nm]]),
        err_expected[[stat_nm]],
        info = paste(tstsetup, stat_nm, vsel_fun, sep = "__")
      )
    }
  }
})

test_that("Cox models permit only log-score `stats` on the response scale", {
  # A minimal `vsel` object is enough, because summary(), plot(), and
  # suggest_size() check the `stats` first. The censoring attribute checks
  # that no censoring warning comes before the error.
  ll_oscale <- structure(function() NULL, cens_var = ~ cens)
  vs_cox <- structure(
    list(refmodel = list(family = list(
      family = "gaussian", family_oscale = "cox", for_latent = TRUE,
      for_augdat = FALSE, cats = NULL, latent_ll_oscale = ll_oscale
    ))),
    class = "vsel"
  )
  for (stat in c("elpd", "mlpd", "gmpd")) {
    expect_true(validate_vsel_object_stats(vs_cox, stat), info = stat)
  }
  for (stat in c("mse", "rmse", "R2", "acc", "auc")) {
    for (vsel_fun in vsel_funs) {
      expect_no_warning(expect_error(
        get(vsel_fun, mode = "function")(vs_cox, stat = stat),
        "and a reference model of family `cox`",
        info = paste(stat, vsel_fun, sep = "__")
      ))
    }
  }
  for (stat in c("mse", "rmse", "R2")) {
    # on the latent scale, the statistics stay available
    expect_true(validate_vsel_object_stats(vs_cox, stat, resp_oscale = FALSE),
                info = stat)
  }
  # custom performance statistics stay available
  expect_warning(
    expect_true(validate_vsel_object_stats(
      vs_cox, "my_stat", custom_stats = list(my_stat = function(...) NULL)
    )),
    "does not take censoring into account"
  )
})

# summary() ---------------------------------------------------------------

test_that("invalid `baseline` fails", {
  skip_if_not(run_vs)
  for (tstsetup in kept_tst("vs", names(args_vs), 1)) {
    expect_error(summary(get_vs(tstsetup), baseline = "zzz"),
                 "^Argument 'baseline' must be either 'ref' or 'best'\\.$",
                 info = tstsetup)
  }
})

test_that("summary.vsel(): `deltas` takes \"none\" and \"all\"", {
  skip_if_not(run_vs)
  tstsetups <- kept_tst("vs", names(args_vs), 1)
  skip_if(length(tstsetups) == 0)
  vs <- get_vs(tstsetups[1])
  # the new values give the same summary as the older values:
  for (dlt in list(list("none", FALSE), list("all", TRUE))) {
    expect_equal(summary(vs, deltas = dlt[[1]]),
                 summary(vs, deltas = dlt[[2]]), info = dlt[[1]])
  }
  smmry <- summary(vs)
  expect_false(smmry$deltas)
  expect_output(print(smmry), "with `deltas = \"none\"`", fixed = TRUE)
  expect_output(print(summary(vs, deltas = "all")),
                "with `deltas = \"all\"`", fixed = TRUE)
  # a table has no uncertainty bars:
  for (dlt in c("uncertainty", "mixed")) {
    expect_error(summary(vs, deltas = dlt),
                 "is only available in plot.vsel()", fixed = TRUE,
                 info = dlt)
  }
  expect_error(summary(vs, deltas = "yes"),
               "`deltas` must be \"none\" or \"all\", not the string \"yes\".",
               fixed = TRUE)
})

test_that(paste(
  "`object` of class `vsel` (created by varsel()) and arguments `nterms_max`,",
  "`stats`, and `type` work"
), {
  skip_if_not(run_vs)
  for (tstsetup in kept_tst("smmry_vs", names(args_smmry_vs))) {
    tstsetup_vs <- args_smmry_vs[[tstsetup]]$tstsetup_vsel
    smmry_tester(
      get_smmry_vs(tstsetup),
      vsel_expected = get_vs(tstsetup_vs),
      resp_oscale_expected = args_smmry_vs[[tstsetup]]$resp_oscale %||% TRUE,
      search_trms_empty_size =
        length(args_vs[[tstsetup_vs]]$search_terms) &&
        all(grepl("\\+", args_vs[[tstsetup_vs]]$search_terms)),
      cumul_expected = args_smmry_vs[[tstsetup]]$cumulate,
      info_str = tstsetup,
      stats_expected = args_smmry_vs[[tstsetup]]$stats,
      type_expected = args_smmry_vs[[tstsetup]]$type,
      nterms_max_expected = args_smmry_vs[[tstsetup]]$nterms_max,
      prd_trms_expected = get_vs(tstsetup_vs)$predictor_ranking
    )
  }
})

test_that(paste(
  "`object` of class `vsel` (created by cv_varsel()) and arguments",
  "`nterms_max`, `stats`, and `type` work"
), {
  skip_if_not(run_cvvs)
  for (tstsetup in kept_tst("smmry_cvvs", names(args_smmry_cvvs))) {
    tstsetup_cvvs <- args_smmry_cvvs[[tstsetup]]$tstsetup_vsel
    smmry_tester(
      get_smmry_cvvs(tstsetup),
      vsel_expected = get_cvvs(tstsetup_cvvs),
      resp_oscale_expected = args_smmry_cvvs[[tstsetup]]$resp_oscale %||% TRUE,
      search_trms_empty_size =
        length(args_cvvs[[tstsetup_cvvs]]$search_terms) &&
        all(grepl("\\+", args_cvvs[[tstsetup_cvvs]]$search_terms)),
      cumul_expected = args_smmry_cvvs[[tstsetup]]$cumulate,
      info_str = tstsetup,
      stats_expected = args_smmry_cvvs[[tstsetup]]$stats,
      type_expected = args_smmry_cvvs[[tstsetup]]$type,
      nterms_max_expected = args_smmry_cvvs[[tstsetup]]$nterms_max,
      cv_method_expected =
        args_cvvs[[tstsetup_cvvs]]$cv_method %||% "LOO",
      prd_trms_expected = get_cvvs(tstsetup_cvvs)$predictor_ranking
    )
  }
})

# performances() ----------------------------------------------------------

test_that("`object` of class `vsel` (created by varsel()) works", {
  skip_if_not(run_vs)
  for (tstsetup in kept_tst("perf_vs", names(args_perf_vs))) {
    tstsetup_smmry_vs <- args_perf_vs[[tstsetup]]$tstsetup_smmry_vsel
    performances_tester(
      get_perf_vs(tstsetup),
      smmry_expected = get_smmry_vs(tstsetup_smmry_vs),
      info_str = tstsetup
    )
  }
})

test_that("`object` of class `vsel` (created by cv_varsel()) works", {
  skip_if_not(run_cvvs)
  for (tstsetup in kept_tst("perf_cvvs", names(args_perf_cvvs))) {
    tstsetup_smmry_cvvs <- args_perf_cvvs[[tstsetup]]$tstsetup_smmry_vsel
    performances_tester(
      get_perf_cvvs(tstsetup),
      smmry_expected = get_smmry_cvvs(tstsetup_smmry_cvvs),
      info_str = tstsetup
    )
  }
})

test_that("performances.vsel() is a shortcut", {
  skip_if_not(run_vs)
  skip_if_not(run_cvvs)
  for (tstsetup in kept_tst("perf_vs", names(args_smmry_vs))) {
    args_smmry_i <- args_smmry_vs[[tstsetup]]
    if (any(c("auc") %in% args_smmry_i$stats)) {
      smmry_seed <- list(seed = seed3_tst)
    } else {
      smmry_seed <- list()
    }
    perf_from_vsel <- do.call(performances, c(
      list(object = get_vs(args_smmry_i$tstsetup_vsel)),
      excl_nonargs(args_smmry_i),
      smmry_seed
    ))
    expect_identical(perf_from_vsel, get_perf_vs(tstsetup), info = tstsetup)
  }
  for (tstsetup in kept_tst("perf_cvvs", names(args_smmry_cvvs))) {
    args_smmry_i <- args_smmry_cvvs[[tstsetup]]
    if (any(c("auc") %in% args_smmry_i$stats)) {
      smmry_seed <- list(seed = seed3_tst)
    } else {
      smmry_seed <- list()
    }
    perf_from_vsel <- do.call(performances, c(
      list(object = get_cvvs(args_smmry_i$tstsetup_vsel)),
      excl_nonargs(args_smmry_i),
      smmry_seed
    ))
    expect_identical(perf_from_vsel, get_perf_cvvs(tstsetup), info = tstsetup)
  }
})

# print() -----------------------------------------------------------------

test_that("`x` of class `vselsummary` (based on varsel()) works", {
  skip_if_not(run_vs)
  for (tstsetup in kept_tst("smmry_vs", names(args_smmry_vs))) {
    expect_output(
      print_obj <- print(get_smmry_vs(tstsetup)),
      "Family:.*Link function:.*Formula:.*Observations:",
      info = tstsetup
    )
    expect_identical(print_obj, get_smmry_vs(tstsetup), info = tstsetup)
    if (run_snaps) {
      withr::with_options(list(width = 145), {
        expect_snapshot({
          print(tstsetup)
          print(get_smmry_vs(tstsetup), digits = 6)
        })
      })
    }
  }
})

test_that("`x` of class `vselsummary` (based on cv_varsel())  works", {
  skip_if_not(run_cvvs)
  for (tstsetup in kept_tst("smmry_cvvs", names(args_smmry_cvvs))) {
    args_crr <- args_cvvs[[args_smmry_cvvs[[tstsetup]]$tstsetup_vsel]]
    expect_output(
      print_obj <- print(get_smmry_cvvs(tstsetup)),
      "Family:.*Link function:.*Formula:.*Observations:",
      info = tstsetup
    )
    expect_identical(print_obj, get_smmry_cvvs(tstsetup), info = tstsetup)
    if (run_snaps) {
      withr::with_options(list(width = 145), {
        expect_snapshot({
          print(tstsetup)
          print(get_smmry_cvvs(tstsetup), digits = 6)
        })
      })
    }
  }
})

test_that(paste(
  "`x` of class `vsel` (created by varsel()) and passing arguments to",
  "summary.vsel() works"
), {
  skip_if_not(run_vs)
  for (tstsetup in kept_tst("smmry_vs", names(args_smmry_vs), 1)) {
    args_smmry_vs_i <- args_smmry_vs[[tstsetup]]
    if (any(c("auc") %in% args_smmry_vs_i$stats)) {
      smmry_seed <- list(seed = seed3_tst)
    } else {
      smmry_seed <- list()
    }
    expect_output(
      print_obj <- do.call(print, c(
        list(x = get_vs(args_smmry_vs_i$tstsetup_vsel)),
        excl_nonargs(args_smmry_vs_i),
        smmry_seed
      )),
      "Family:.*Link function:.*Formula:.*Observations:",
      info = tstsetup
    )
    expect_identical(print_obj, get_smmry_vs(tstsetup), info = tstsetup)
  }
})

test_that(paste(
  "`x` of class `vsel` (created by cv_varsel()) and passing arguments to",
  "summary.vsel() works"
), {
  skip_if_not(run_cvvs)
  for (tstsetup in kept_tst("smmry_cvvs", names(args_smmry_cvvs), 1)) {
    args_smmry_cvvs_i <- args_smmry_cvvs[[tstsetup]]
    if (any(c("auc") %in% args_smmry_cvvs_i$stats)) {
      smmry_seed <- list(seed = seed3_tst)
    } else {
      smmry_seed <- list()
    }
    expect_output(
      print_obj <- do.call(print, c(
        list(x = get_cvvs(args_smmry_cvvs_i$tstsetup_vsel)),
        excl_nonargs(args_smmry_cvvs_i),
        smmry_seed
      )),
      "Family:.*Link function:.*Formula:.*Observations:",
      info = tstsetup
    )
    expect_identical(print_obj, get_smmry_cvvs(tstsetup), info = tstsetup)
  }
})

# plot() ------------------------------------------------------------------

args_common_for_rk_NA <- c(
  "tstsetup_vsel", "deltas", "text_angle", "nterms_max", "ranking_nterms_max",
  "size_position", "show_cv_proportions"
)
args_common_for_rk_max_vs <- c(
  "tstsetup_vsel", "deltas", "text_angle", "nterms_max", "ranking_abbreviate",
  "ranking_repel", "size_position", "show_cv_proportions"
)
args_common_for_rk_max_cvvs <- c(
  "tstsetup_vsel", "deltas", "text_angle", "nterms_max", "ranking_abbreviate",
  "ranking_repel", "ranking_colored", "cumulate", "size_position",
  "show_cv_proportions"
)

test_that("`x` of class `vsel` (created by varsel()) works", {
  skip_if_not(run_vs)
  for (tstsetup in kept_tst("plot_vs", names(args_plot_vs))) {
    args_plot_i <- args_plot_vs[[tstsetup]]
    if (identical(args_plot_i$ranking_nterms_max, NA)) {
      matches_tstsetup <- sapply(
        setdiff(names(args_plot_vs), tstsetup),
        function(tstsetup2) {
          common_for_rk_NA <- intersect(args_common_for_rk_NA,
                                        names(args_plot_i))
          args_plot_i2 <- args_plot_vs[[tstsetup2]]
          common_for_rk_NA2 <- intersect(args_common_for_rk_NA,
                                         names(args_plot_i2))
          if (!setequal(common_for_rk_NA, common_for_rk_NA2)) {
            return(FALSE)
          }
          identical(args_plot_i[common_for_rk_NA],
                    args_plot_i2[common_for_rk_NA])
        }
      )
      if (any(matches_tstsetup)) {
        tstsetup_target <- names(which.max(matches_tstsetup))
      } else {
        tstsetup_target <- tstsetup
      }
    } else if (length(args_plot_i$ranking_nterms_max) &&
               identical(args_plot_i$ranking_nterms_max,
                         args_plot_i$nterms_max)) {
      matches_tstsetup <- sapply(
        setdiff(names(args_plot_vs), tstsetup),
        function(tstsetup2) {
          common_for_rk_max <- intersect(args_common_for_rk_max_vs,
                                         names(args_plot_i))
          args_plot_i2 <- args_plot_vs[[tstsetup2]]
          common_for_rk_max2 <- intersect(args_common_for_rk_max_vs,
                                          names(args_plot_i2))
          if (!setequal(common_for_rk_max, common_for_rk_max2)) {
            return(FALSE)
          }
          identical(args_plot_i[common_for_rk_max],
                    args_plot_i2[common_for_rk_max])
        }
      )
      if (any(matches_tstsetup)) {
        tstsetup_target <- names(which.max(matches_tstsetup))
      } else {
        tstsetup_target <- tstsetup
      }
    } else if (args_plot_i$ranking_colored || args_plot_i$cumulate) {
      not_common_here <- c("ranking_colored", "cumulate")
      matches_tstsetup <- sapply(
        setdiff(names(args_plot_vs), tstsetup),
        function(tstsetup2) {
          args_plot_i2 <- args_plot_vs[[tstsetup2]]
          if (!setequal(names(args_plot_i), names(args_plot_i2))) {
            return(FALSE)
          }
          identical(args_plot_i[setdiff(names(args_plot_i), not_common_here)],
                    args_plot_i2[setdiff(names(args_plot_i2), not_common_here)])
        }
      )
      if (any(matches_tstsetup)) {
        tstsetup_target <- names(which.max(matches_tstsetup))
      } else {
        tstsetup_target <- tstsetup
      }
    } else {
      tstsetup_target <- tstsetup
    }
    plot_vsel_tester(
      get_plot_vs(tstsetup),
      nterms_max_expected = args_plot_i$nterms_max %||%
        args_vs[[args_plot_i$tstsetup_vsel]]$nterms_max,
      rk_max_expected = args_plot_i$ranking_nterms_max,
      rk_expected = ranking(get_vs(args_plot_i$tstsetup_vsel))[["fulldata"]],
      abbv_expected = args_plot_i$ranking_abbreviate,
      abbv_args_expected = args_plot_i$ranking_abbreviate_args,
      info_str = tstsetup_target
    )
  }
})

test_that("`x` of class `vsel` (created by cv_varsel()) works", {
  skip_if_not(run_cvvs)
  for (tstsetup in kept_tst("plot_cvvs", names(args_plot_cvvs))) {
    args_plot_i <- args_plot_cvvs[[tstsetup]]
    if (identical(args_plot_i$ranking_nterms_max, NA)) {
      matches_tstsetup <- sapply(
        setdiff(names(args_plot_cvvs), tstsetup),
        function(tstsetup2) {
          common_for_rk_NA <- intersect(args_common_for_rk_NA,
                                        names(args_plot_i))
          args_plot_i2 <- args_plot_cvvs[[tstsetup2]]
          common_for_rk_NA2 <- intersect(args_common_for_rk_NA,
                                         names(args_plot_i2))
          if (!setequal(common_for_rk_NA, common_for_rk_NA2)) {
            return(FALSE)
          }
          identical(args_plot_i[common_for_rk_NA],
                    args_plot_i2[common_for_rk_NA])
        }
      )
      if (any(matches_tstsetup)) {
        tstsetup_target <- names(which.max(matches_tstsetup))
      } else {
        tstsetup_target <- tstsetup
      }
    } else if (length(args_plot_i$ranking_nterms_max) &&
               identical(args_plot_i$ranking_nterms_max,
                         args_plot_i$nterms_max)) {
      matches_tstsetup <- sapply(
        setdiff(names(args_plot_cvvs), tstsetup),
        function(tstsetup2) {
          common_for_rk_max <- intersect(args_common_for_rk_max_cvvs,
                                         names(args_plot_i))
          args_plot_i2 <- args_plot_cvvs[[tstsetup2]]
          common_for_rk_max2 <- intersect(args_common_for_rk_max_cvvs,
                                          names(args_plot_i2))
          if (!setequal(common_for_rk_max, common_for_rk_max2)) {
            return(FALSE)
          }
          identical(args_plot_i[common_for_rk_max],
                    args_plot_i2[common_for_rk_max])
        }
      )
      if (any(matches_tstsetup)) {
        tstsetup_target <- names(which.max(matches_tstsetup))
      } else {
        tstsetup_target <- tstsetup
      }
    } else {
      tstsetup_target <- tstsetup
    }
    plot_vsel_tester(
      get_plot_cvvs(tstsetup),
      nterms_max_expected = args_plot_i$nterms_max %||%
        args_cvvs[[args_plot_i$tstsetup_vsel]]$nterms_max,
      rk_max_expected = args_plot_i$ranking_nterms_max,
      rk_expected = ranking(get_cvvs(args_plot_i$tstsetup_vsel))[["fulldata"]],
      abbv_expected = args_plot_i$ranking_abbreviate,
      abbv_args_expected = args_plot_i$ranking_abbreviate_args,
      info_str = tstsetup_target
    )
  }
})

test_that("arguments without an effect do not change the plot", {
  skip_if_not(run_vs)
  skip_if_not_installed("ggrepel")
  for (tstsetup in kept_tst("vs", names(args_vs), 1)) {
    # The data of all layers and the labels of the x-axis:
    plot_content <- function(...) {
      built <- ggplot2::ggplot_build(plot(get_vs(tstsetup), ...))
      list(data = built$data,
           x_labels = built$layout$panel_params[[1]]$x$get_labels(),
           x_title = built$plot$labels$x)
    }
    # varsel() output has no CV ranking proportions:
    expect_equal(
      plot_content(show_cv_proportions = TRUE, ranking_colored = TRUE,
                   cumulate = TRUE),
      plot_content(), info = tstsetup
    )
    # Without the predictor ranking, its format does not matter:
    expect_equal(
      plot_content(ranking_nterms_max = NA, size_position = "primary_x_bottom",
                   ranking_abbreviate = TRUE, ranking_repel = "text"),
      plot_content(ranking_nterms_max = NA, size_position = "primary_x_bottom"),
      info = tstsetup
    )
    expect_false(isTRUE(all.equal(
      plot_content(ranking_nterms_max = NA, size_position = "primary_x_bottom"),
      plot_content()
    )), info = tstsetup)
  }
})

test_that("invalid `baseline` fails", {
  skip_if_not(run_vs)
  for (tstsetup in kept_tst("vs", names(args_vs), 1)) {
    expect_error(
      plot(get_vs(tstsetup), baseline = "zzz"),
      "^Argument 'baseline' must be either 'ref' or 'best'\\.$",
      info = tstsetup
    )
  }
})

test_that("invalid `nterms_max` fails", {
  skip_if_not(run_vs)
  for (tstsetup in kept_tst("vs", names(args_vs), 1)) {
    expect_error(
      plot(get_vs(tstsetup), nterms_max = 0),
      "^`nterms_max` must be a whole number",
      info = tstsetup
    )
  }
})

test_that(paste(
  "`nterms_max` is capped to the maximum model size (for varsel() output)"
), {
  skip_if_not(run_vs)
  tstsetups <- grep(paste("\\.default_nterms_max_smmry", "\\.default_rk_max",
                          "\\.default_abbv", "\\.default_repel", "\\.colFALSE",
                          "\\.cuFALSE", "\\.default_angle", sep = ".*"),
                    names(args_plot_vs), value = TRUE)
  for (tstsetup in kept_tst("plot_vs", tstsetups)) {
    args_plot_i <- args_plot_vs[[tstsetup]]
    nterms_max_crr <- args_vs[[args_plot_i$tstsetup_vsel]]$nterms_max + 1L
    deltas_crr <- args_plot_i$deltas %||% FALSE
    if (any(c("auc") %in% args_plot_i$stats)) {
      seed_crr <- seed3_tst
    } else {
      seed_crr <- NA
    }
    plot_capped <- plot(get_vs(args_plot_i$tstsetup_vsel),
                        stats = args_plot_i$stats,
                        deltas = deltas_crr,
                        nterms_max = nterms_max_crr,
                        seed = seed_crr)
    plot_vsel_tester(
      plot_capped,
      nterms_max_expected = nterms_max_crr,
      rk_max_expected = args_plot_i$ranking_nterms_max,
      rk_expected = ranking(get_vs(args_plot_i$tstsetup_vsel))[["fulldata"]],
      abbv_expected = args_plot_i$ranking_abbreviate,
      abbv_args_expected = args_plot_i$ranking_abbreviate_args,
      info_str = tstsetup
    )
  }
})

test_that(paste(
  "`nterms_max` is capped to the maximum model size (for cv_varsel() output)"
), {
  skip_if_not(run_cvvs)
  tstsetups <- grep(paste("\\.default_nterms_max_smmry", "\\.default_rk_max",
                          "\\.default_abbv", "\\.default_repel", "\\.colFALSE",
                          "\\.cuFALSE", "\\.default_angle", sep = ".*"),
                    names(args_plot_cvvs), value = TRUE)
  for (tstsetup in kept_tst("plot_cvvs", tstsetups)) {
    args_plot_i <- args_plot_cvvs[[tstsetup]]
    nterms_max_crr <- args_cvvs[[args_plot_i$tstsetup_vsel]]$nterms_max + 1L
    deltas_crr <- args_plot_i$deltas %||% FALSE
    if (any(c("auc") %in% args_plot_i$stats)) {
      seed_crr <- seed3_tst
    } else {
      seed_crr <- NA
    }
    plot_capped <- plot(get_cvvs(args_plot_i$tstsetup_vsel),
                        stats = args_plot_i$stats,
                        deltas = deltas_crr,
                        nterms_max = nterms_max_crr,
                        seed = seed_crr)
    plot_vsel_tester(
      plot_capped,
      nterms_max_expected = nterms_max_crr,
      rk_max_expected = args_plot_i$ranking_nterms_max,
      rk_expected = ranking(get_cvvs(args_plot_i$tstsetup_vsel))[["fulldata"]],
      abbv_expected = args_plot_i$ranking_abbreviate,
      abbv_args_expected = args_plot_i$ranking_abbreviate_args,
      info_str = tstsetup
    )
  }
})

# suggest_size() ----------------------------------------------------------

test_that("`stat` of invalid length fails", {
  stopifnot(length(stats_common) > 1)
  skip_if_not(run_vs)
  for (tstsetup in kept_tst("vs", names(args_vs), 1)) {
    expect_error(
      suggest_size(get_vs(tstsetup), stat = stats_common),
      paste0("^`stat` must be one statistic, not ", length(stats_common),
             "\\.$"),
      info = tstsetup
    )
  }
})

test_that("`stat` works", {
  skip_if_not(run_vs)
  tstsetups <- unname(unlist(lapply(mod_nms, function(mod_nm) {
    unlist(lapply(fam_nms, function(fam_nm) {
      kept_tst("smmry_vs",
               grep(paste0("\\.", mod_nm, "\\.", fam_nm), names(args_smmry_vs),
                    value = TRUE), 1)
    }))
  })))
  tstsetups <- union(tstsetups,
                     grep("\\.augdat\\..*\\.default_stats\\.",
                          names(args_smmry_vs), value = TRUE))
  for (tstsetup in kept_tst("smmry_vs", tstsetups)) {
    tstsetup_vs <- args_smmry_vs[[tstsetup]]$tstsetup_vsel
    fam_crr <- args_vs[[tstsetup_vs]]$fam_nm
    prj_crr <- args_vs[[tstsetup_vs]]$prj_nm
    stat_crr_nm <- switch(prj_crr,
                          "augdat" = "augdat_stats",
                          switch(fam_crr,
                                 "brnll" = "binom_stats",
                                 "binom" = "binom_stats",
                                 "common_stats"))
    stat_vec <- stats_tst[[stat_crr_nm]]$stats
    for (stat_crr in stat_vec) {
      if (stat_crr %in% c("auc")) {
        suggsize_seed <- seed3_tst
      } else {
        suggsize_seed <- NULL
      }
      # Warnings are suppressed, but a suggested size of nterms_max (because of
      # a search which was terminated too early) is tested below:
      suggsize <- suppressWarnings(
        suggest_size(get_vs(tstsetup_vs), stat = stat_crr, seed = suggsize_seed)
      )
      expect_length(suggsize, 1)
      expect_true(is.vector(suggsize, "numeric"),
                  info = paste(tstsetup, stat_crr, sep = "__"))
      expect_true(suggsize >= 0, info = paste(tstsetup, stat_crr, sep = "__"))
      # If the search was terminated early and no submodel satisfies the
      # criterion, suggest_size() should return nterms_max:
      expect_true(suggsize <= get_vs(tstsetup_vs)$nterms_max,
                  info = paste(tstsetup, stat_crr, sep = "__"))
    }
  }
})

test_that("returns nterms_max when no criterion is met", {
  skip_if_not(run_vs)
  tstsetup <- kept_tst("vs", names(args_vs), 1)
  suggsize <- suppressWarnings(
    suggest_size(get_vs(tstsetup), stat = "elpd", pct = -1.0)
  )
  expect_identical(suggsize, get_vs(tstsetup)$nterms_max,
                   info = tstsetup)
})

# ranking() ---------------------------------------------------------------

test_that("`object` of class `vsel` (created by varsel()) works", {
  skip_if_not(run_vs)
  for (tstsetup in kept_tst("rk_vs", names(args_rk_vs))) {
    tstsetup_vs <- args_rk_vs[[tstsetup]]$tstsetup_vsel
    nterms_max_expected_crr <- args_rk_vs[[tstsetup]][["nterms_max"]]
    ranking_tester(
      get_rk_vs(tstsetup),
      fulldata_expected = get_vs(tstsetup_vs)[["predictor_ranking"]],
      foldwise_expected = NULL,
      nterms_max_expected = nterms_max_expected_crr,
      info_str = tstsetup
    )
  }
})

test_that("`object` of class `vsel` (created by cv_varsel()) works", {
  skip_if_not(run_cvvs)
  for (tstsetup in kept_tst("rk_cvvs", names(args_rk_cvvs))) {
    tstsetup_cvvs <- args_rk_cvvs[[tstsetup]]$tstsetup_vsel
    nterms_max_expected_crr <- args_rk_cvvs[[tstsetup]][["nterms_max"]]
    ranking_tester(
      get_rk_cvvs(tstsetup),
      fulldata_expected = get_cvvs(tstsetup_cvvs)[["predictor_ranking"]],
      foldwise_expected = get_cvvs(tstsetup_cvvs)[["predictor_ranking_cv"]],
      nterms_max_expected = nterms_max_expected_crr,
      info_str = tstsetup
    )
  }
})

# cv_proportions() --------------------------------------------------------

test_that("`object` of class `ranking` (based on varsel() output) fails", {
  skip_if_not(run_vs)
  for (tstsetup in names(args_pr_vs)) {
    args_pr_vs_i <- args_pr_vs[[tstsetup]]
    if (is_dropped_tst("rk_vs", args_pr_vs_i$tstsetup_rk)) next
    rk_crr <- get_rk_vs(args_pr_vs_i$tstsetup_rk)
    expect_error(
      do.call(cv_proportions, c(
        list(object = rk_crr),
        excl_nonargs(args_pr_vs_i)
      )),
      err_no_foldwise_rk,
      info = args_pr_vs_i$tstsetup_rk
    )
  }
})

test_that(paste(
  "`object` of class `ranking` (based on cv_varsel() output) fails if",
  "appropriate"
), {
  skip_if_not(run_cvvs)
  for (tstsetup in names(args_pr_cvvs_err)) {
    args_pr_cvvs_i <- args_pr_cvvs_err[[tstsetup]]
    if (is_dropped_tst("rk_cvvs", args_pr_cvvs_i$tstsetup_rk)) next
    rk_crr <- get_rk_cvvs(args_pr_cvvs_i$tstsetup_rk)
    expect_error(
      do.call(cv_proportions, c(
        list(object = rk_crr),
        excl_nonargs(args_pr_cvvs_i)
      )),
      err_pr_cvvs[[tstsetup]],
      info = args_pr_cvvs_i$tstsetup_rk
    )
  }
})

test_that(paste(
  "`object` of class `ranking` (based on cv_varsel() output) works (if",
  "appropriate)"
), {
  skip_if_not(run_cvvs)
  for (tstsetup in kept_tst("pr_cvvs", names(args_pr_cvvs))) {
    tstsetup_cvvs <- args_pr_cvvs[[tstsetup]]$tstsetup_vsel
    tstsetup_rk <- args_pr_cvvs[[tstsetup]]$tstsetup_rk
    nterms_max_expected_crr <- args_rk_cvvs[[tstsetup_rk]][["nterms_max"]]
    if (is.null(nterms_max_expected_crr)) {
      nterms_max_expected_crr <- args_cvvs[[tstsetup_cvvs]][["nterms_max"]]
      if (length(args_cvvs[[tstsetup_cvvs]]$search_terms) &&
          all(grepl("\\+", args_cvvs[[tstsetup_cvvs]]$search_terms))) {
        # This is the "empty_size" setting, so we have to subtract the skipped
        # model size (see issue #307):
        nterms_max_expected_crr <- nterms_max_expected_crr - 1L
      }
    }
    cv_proportions_tester(
      get_pr_cvvs(tstsetup),
      cumulate_expected = args_pr_cvvs[[tstsetup]][["cumulate"]],
      nterms_max_expected = nterms_max_expected_crr,
      cnms_expected = get_cvvs(tstsetup_cvvs)[["predictor_ranking"]],
      info_str = tstsetup
    )
  }
})

test_that("cv_proportions.vsel() is a shortcut", {
  skip_if_not(run_cvvs)
  for (tstsetup in kept_tst("pr_cvvs", names(args_pr_cvvs))) {
    args_pr_cvvs_i <- args_pr_cvvs[[tstsetup]]
    args_rk_cvvs_i <- args_rk_cvvs[[args_pr_cvvs_i$tstsetup_rk]]
    pr_from_vsel <- do.call(cv_proportions, c(
      list(object = get_cvvs(args_pr_cvvs_i$tstsetup_vsel)),
      excl_nonargs(args_pr_cvvs_i), excl_nonargs(args_rk_cvvs_i)
    ))
    expect_identical(pr_from_vsel, get_pr_cvvs(tstsetup), info = tstsetup)
  }
})

ntrms <- 9L
rk_fdata <- rev(head(letters, ntrms))
rk_fwise <- do.call(rbind, lapply(seq_len(ntrms), function(idx_trm) {
  c(tail(rk_fdata, -idx_trm), head(rk_fdata, idx_trm))
}))
rk <- structure(
  list(fulldata = rk_fdata,
       foldwise = rk_fwise),
  class = "ranking"
)
# With `cumulate = FALSE`:
pr_cF <- cv_proportions(rk)
# With `cumulate = TRUE`:
pr_cT <- cv_proportions(rk, cumulate = TRUE)

test_that("`cumulate = TRUE` works", {
  pr_cT_ch <- structure(apply(pr_cF, 2, cumsum),
                        class = c("cv_proportions_cumul", "cv_proportions"))
  rownames(pr_cT_ch) <- paste0("<=", seq_len(nrow(pr_cT_ch)))
  expect_identical(pr_cT, pr_cT_ch)
})

test_that("ranking proportions are computed correctly", {
  skip_on_cran()
  tol_abs <- sqrt(.Machine$double.eps)
  # With `cumulate = FALSE`:
  cv_proportions_tester(pr_cF, nterms_max_expected = ntrms,
                        cnms_expected = rk_fdata, info_str = "cumulate = FALSE")
  expect_equal(as.vector(pr_cF), rep(1 / ntrms, ntrms^2),
               info = "cumulate = FALSE")
  expect_equal(unname(rowSums(pr_cF)), rep(1, ntrms), info = "cumulate = FALSE")
  expect_equal(unname(colSums(pr_cF)), rep(1, ntrms), info = "cumulate = FALSE")

  # With `cumulate = TRUE`:
  cv_proportions_tester(pr_cT, cumulate_expected = TRUE,
                        nterms_max_expected = ntrms, cnms_expected = rk_fdata,
                        info_str = "cumulate = TRUE")
  pr_cT_expected <- matrix(1:ntrms / ntrms, nrow = ntrms, ncol = ntrms)
  class(pr_cT_expected) <- c("cv_proportions_cumul", "cv_proportions")
  expect_equal(pr_cT, pr_cT_expected, ignore_attr = TRUE,
               tolerance = 1e2 * .Machine$double.eps,
               info = "cumulate = TRUE")
  # Each column has an element equal to 1:
  expect_all_true_tst(apply(pr_cT, 2, function(x_col) {
    any(abs(x_col - 1) < tol_abs)
  }), info = "cumulate = TRUE")
})

# plot.cv_proportions() ---------------------------------------------------

test_that("`x` of class `cv_proportions` works", {
  skip_if_not(run_cvvs)
  for (tstsetup in kept_tst("plotpr", names(args_plotpr))) {
    expect_s3_class(get_plotpr(tstsetup), c("gg", "ggplot"))
    if (run_snaps) {
      expect_doppelganger_cust(tstsetup, get_plotpr(tstsetup))
    }
  }
})

test_that("plot.ranking() is a shortcut", {
  skip_if_not(run_cvvs)
  for (tstsetup in kept_tst("plotpr", names(args_plotpr))) {
    args_plotpr_i <- args_plotpr[[tstsetup]]
    plotpr_from_rk <- do.call(plot, c(
      list(x = get_rk_cvvs(args_plotpr_i$tstsetup_rk)),
      excl_nonargs(args_plotpr_i),
      excl_nonargs(args_pr_cvvs[[args_plotpr_i$tstsetup_pr]])
    ))
    expect_s3_class(plotpr_from_rk, c("gg", "ggplot"))
    if (run_snaps) {
      expect_doppelganger_cust(tstsetup, plotpr_from_rk)
    }
  }
})

ntrms <- 20L
pr_dummy <- matrix(seq(0, 1, length.out = ntrms^2), nrow = ntrms, ncol = ntrms,
                   dimnames = list("size" = as.character(seq_len(ntrms)),
                                   "predictor" = paste0("x", seq_len(ntrms))))
class(pr_dummy) <- "cv_proportions"
prc_dummy <- pr_dummy
rownames(prc_dummy) <- paste0("<=", rownames(pr_dummy))
class(prc_dummy) <- c("cv_proportions_cumul", class(pr_dummy))

plotpr_dummy <- plot(pr_dummy)
plotprc_dummy <- plot(prc_dummy)

test_that("color gradient behaves as expected", {
  expect_s3_class(plotpr_dummy, c("gg", "ggplot"))
  expect_s3_class(plotprc_dummy, c("gg", "ggplot"))
  if (run_snaps) {
    vdiffr::expect_doppelganger("plotpr_dummy", plotpr_dummy)
    vdiffr::expect_doppelganger("plotprc_dummy", plotprc_dummy)
  }
})

test_that("`text_angle` works", {
  plotpr_dummy_angle <- plot(pr_dummy, text_angle = 60)
  plotprc_dummy_angle <- plot(prc_dummy, text_angle = 60)
  expect_s3_class(plotpr_dummy_angle, c("gg", "ggplot"))
  expect_s3_class(plotprc_dummy_angle, c("gg", "ggplot"))
  if (run_snaps) {
    vdiffr::expect_doppelganger("plotpr_dummy_angle", plotpr_dummy_angle)
    vdiffr::expect_doppelganger("plotprc_dummy_angle", plotprc_dummy_angle)
  }
})

test_that("the ggplot can be modified", {
  plotpr_dummy_mod <- plotpr_dummy + theme(legend.position = "none")
  plotprc_dummy_mod <- plotprc_dummy + theme(legend.position = "none")
  expect_s3_class(plotpr_dummy_mod, c("gg", "ggplot"))
  expect_s3_class(plotprc_dummy_mod, c("gg", "ggplot"))
  if (run_snaps) {
    vdiffr::expect_doppelganger("plotpr_dummy_mod", plotpr_dummy_mod)
    vdiffr::expect_doppelganger("plotprc_dummy_mod", plotprc_dummy_mod)
  }
})

test_that("the text size in the tiles follows the theme font size", {
  # Layer 1 is geom_tile(), layer 2 is geom_text():
  for (plotpr_i in list(plotpr_dummy, plotprc_dummy)) {
    ld <- ggplot2::layer_data(plotpr_i + theme_grey(base_size = 20), 2)
    expect_equal(unique(ld$size), 20 * 0.7 / ggplot2::.pt)
    ld <- ggplot2::layer_data(
      plotpr_i + theme(geom = element_geom(fontsize = 8)), 2
    )
    expect_equal(unique(ld$size), 8 * 0.7 / ggplot2::.pt)
  }
})

# Interval of "acc" ---------------------------------------------------------

test_that("\"acc\" has a logit-normal interval without a baseline", {
  n <- 20
  y <- c(rep(1, 18), rep(0, 2))
  y_wobs_test <- list(y = y, wobs = rep(1, n))
  # 18 of 20 observations classified correctly:
  smmrs <- list(mu = rep(0.8, n), lppd = rep(-0.3, n))
  alpha <- 0.1
  value_exp <- 0.9
  se_exp <- sd(y) / sqrt(n)
  sd_logit <- se_exp / (value_exp * (1 - value_exp))
  for (stat in c("acc", "pctcorr")) {
    res <- get_stat(smmrs, y_wobs_test = y_wobs_test, stat = stat,
                    alpha = alpha)
    expect_equal(res$value, value_exp, tolerance = 1e-12, info = stat)
    expect_equal(res$se, se_exp, tolerance = 1e-12, info = stat)
    expect_equal(res$lq, plogis(qnorm(alpha / 2, qlogis(value_exp), sd_logit)),
                 tolerance = 1e-12, info = stat)
    expect_equal(res$uq,
                 plogis(qnorm(1 - alpha / 2, qlogis(value_exp), sd_logit)),
                 tolerance = 1e-12, info = stat)
    # Values computed by hand:
    expect_equal(c(res$lq, res$uq), c(0.7190, 0.9694), tolerance = 1e-4,
                 info = stat)
    # The normal approximation would exceed 1 here:
    expect_gt(qnorm(1 - alpha / 2, value_exp, se_exp), 1)
    expect_lt(res$uq, 1)
  }

  # All observations classified correctly or all wrongly. Where `long double`
  # has only `double` precision (as on arm64 macOS), the weighted mean in
  # .weighted_sd() can differ from 1 by one ulp, so the standard error is below
  # 1e-16 and not exactly 0:
  res <- get_stat(list(mu = y, lppd = rep(-0.1, n)), y_wobs_test = y_wobs_test,
                  stat = "acc", alpha = alpha)
  expect_equal(c(res$value, res$se, res$lq, res$uq), c(1, 0, 1, 1),
               tolerance = 1e-12)
  res <- get_stat(list(mu = 1 - y, lppd = rep(-1, n)),
                  y_wobs_test = y_wobs_test, stat = "acc", alpha = alpha)
  expect_identical(c(res$value, res$se, res$lq, res$uq), c(0, 0, 0, 0))

  # `NA` predictions (as for a `datafit`):
  res <- get_stat(list(mu = rep(NA, n), lppd = rep(NA, n)),
                  y_wobs_test = y_wobs_test, stat = "acc", alpha = alpha)
  expect_all_true_tst(is.na(c(res$value, res$lq, res$uq)))

  # Subsampled LOO-CV with an estimate above 1 uses the normal approximation:
  loo_inds <- seq(1, 19, by = 2)
  mu_fast <- y
  mu_fast[loo_inds[1:4]] <- 1 - y[loo_inds[1:4]]
  res <- get_stat(list(mu = y, lppd = rep(-0.1, n)),
                  summaries_fast = list(mu = mu_fast, lppd = rep(-0.1, n)),
                  loo_inds = loo_inds, y_wobs_test = y_wobs_test, stat = "acc",
                  alpha = alpha)
  expect_equal(res$value, 1.2, tolerance = 1e-12)
  expect_gt(res$se, 0)
  expect_equal(res$lq, qnorm(alpha / 2, res$value, res$se), tolerance = 1e-12)
  expect_equal(res$uq, qnorm(1 - alpha / 2, res$value, res$se),
               tolerance = 1e-12)

  # With a baseline, the interval of the difference is normal:
  # (17 of 20 observations classified correctly)
  smmrs_base <- list(mu = c(rep(1, 17), 0, 1, 1), lppd = rep(-0.4, n))
  res <- get_stat(smmrs, summaries_baseline = smmrs_base,
                  y_wobs_test = y_wobs_test, stat = "acc", alpha = alpha)
  expect_equal(res$value, 0.05, tolerance = 1e-12)
  expect_equal(res$lq, qnorm(alpha / 2, res$value, res$se), tolerance = 1e-12)
  expect_equal(res$uq, qnorm(1 - alpha / 2, res$value, res$se),
               tolerance = 1e-12)
})

test_that(paste("a negative variance estimate from subsampled LOO-CV gives a",
                "warning and a standard error of 0"), {
  # Submodel, baseline and fast predictions for 20 observations, with 3
  # observations in the subsample:
  gen_smmrs <- function(seed) {
    set.seed(seed)
    n <- 20
    y <- rnorm(n)
    mu_base <- y + rnorm(n)
    mu <- mu_base + rnorm(n, sd = 0.3)
    mu_fast <- mu + rnorm(n, sd = 0.5)
    loo_inds <- sort(sample(n, 3))
    lppd <- rep(-1, n)
    list(sub = list(mu = mu, lppd = lppd),
         base = list(mu = mu_base, lppd = lppd),
         fast = list(mu = mu_fast, lppd = lppd), loo_inds = loo_inds,
         y_wobs_test = list(y = y, wobs = rep(1, n)))
  }
  get_stat_negvar <- function(d, stat, subsmpl = TRUE) {
    n_warn <- 0L
    res <- withCallingHandlers(
      get_stat(d$sub, summaries_baseline = d$base,
               summaries_fast = if (subsmpl) d$fast,
               loo_inds = if (subsmpl) d$loo_inds,
               y_wobs_test = d$y_wobs_test, stat = stat, alpha = 0.1),
      projpred_negvar = function(w) {
        n_warn <<- n_warn + 1L
        invokeRestart("muffleWarning")
      }
    )
    c(res, list(n_warn = n_warn))
  }

  # For these seeds, the variance estimate of the difference is negative with
  # subsampling (rmse: -0.0049, mse: -0.047, R2: -0.0090; the threshold for an
  # error or a warning is about -1.5e-5). Full LOO-CV with the same data gives a
  # positive estimate:
  for (stat_seed in list(list(stat = "rmse", seed = 9L),
                         list(stat = "mse", seed = 169L),
                         list(stat = "R2", seed = 169L))) {
    stat <- stat_seed$stat
    d <- gen_smmrs(stat_seed$seed)
    res <- get_stat_negvar(d, stat)
    expect_identical(res$n_warn, 1L, info = stat)
    expect_identical(res$se, 0, info = stat)
    expect_identical(c(res$lq, res$uq), rep(res$value, 2), info = stat)
    res <- get_stat_negvar(d, stat, subsmpl = FALSE)
    expect_identical(res$n_warn, 0L, info = stat)
    expect_gt(res$se, 0, label = paste("full-LOO SE of", stat))
  }

  # Without `neg_to_zero = TRUE`, a negative input is still an error:
  expect_error(sqrt_cut0(-0.005), "Negative")

  # .tabulate_stats() gives one warning that names the columns and sizes:
  d <- gen_smmrs(9)
  vs <- list(
    summaries = list(ref = d$base, sub = list(d$sub)),
    summaries_fast = list(sub = list(d$fast)),
    loo_inds = d$loo_inds, y_wobs_test = d$y_wobs_test, type_test = "LOO",
    refmodel = list(family = list(family = "gaussian", for_latent = FALSE,
                                  for_augdat = FALSE))
  )
  tabulate_warns <- function(...) {
    warns <- character()
    tab <- withCallingHandlers(
      .tabulate_stats(vs, "rmse", alpha = 0.1, ...),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    list(tab = tab, warns = warns)
  }
  # Without a baseline, only the difference to the reference model warns:
  out <- tabulate_warns()
  expect_length(out$warns, 1)
  expect_match(out$warns, "estimate for `rmse.diff` (size 0). The",
               fixed = TRUE)
  expect_identical(out$tab$diff.se[out$tab$size == 0], 0)
  expect_gt(out$tab$se[out$tab$size == 0], 0)
  # With the reference model as the baseline, both columns warn:
  out <- tabulate_warns(nfeat_baseline = Inf)
  expect_length(out$warns, 1)
  expect_match(out$warns, "estimate for `rmse` (size 0), `rmse.diff` (size 0).",
               fixed = TRUE)
  expect_identical(out$tab$se[out$tab$size == 0], 0)
  # Internal calls can turn off the warning:
  out <- tabulate_warns(nfeat_baseline = Inf, warn_negvar = FALSE)
  expect_length(out$warns, 0)
})

test_that("plot.vsel() names the logit-normal interval of \"acc\"", {
  skip_if_not(run_vs)
  tstsetups <- Filter(function(tstsetup) {
    fam <- get_vs(tstsetup)$refmodel$family
    identical(fam$family, "binomial") && !fam$for_latent
  }, kept_tst("vs", names(args_vs)))
  skip_if(length(tstsetups) == 0, "no binomial `vsel` object in the setup")
  vs <- get_vs(tstsetups[1])
  pp <- suppressMessages(plot(vs, stats = "acc", deltas = FALSE))
  expect_match(pp$labels$subtitle, "logit-normal-approximation")
  pp <- suppressMessages(plot(vs, stats = "acc", deltas = TRUE))
  expect_match(pp$labels$subtitle, " normal-approximation")
  expect_no_match(pp$labels$subtitle, "logit")
  pp <- suppressMessages(plot(vs, stats = "acc", deltas = "mixed"))
  expect_match(pp$labels$subtitle, " normal-approximation")
  expect_no_match(pp$labels$subtitle, "logit")
  for (stats in list(c("elpd", "acc"), c("mse", "acc"))) {
    pp <- suppressMessages(plot(vs, stats = stats, deltas = FALSE))
    expect_no_match(pp$labels$subtitle, "normal-approximation",
                    info = paste(stats, collapse = ","))
  }
})

test_that("plot.vsel(): `deltas`, the y-axis titles, and `show_subtitle`", {
  skip_if_not(run_vs)
  tstsetups <- Filter(function(tstsetup) {
    !get_vs(tstsetup)$refmodel$family$for_latent
  }, kept_tst("vs", names(args_vs)))
  skip_if(length(tstsetups) == 0, "no non-latent `vsel` object in the setup")
  vs <- get_vs(tstsetups[1])
  all_layer_data <- function(pp) {
    lapply(seq_along(pp$layers), ggplot2::layer_data, plot = pp)
  }
  # the new values give the same plot as the older values:
  for (dlt in list(list("none", FALSE), list("all", TRUE),
                   list("uncertainty", "mixed"))) {
    pp_new <- plot(vs, deltas = dlt[[1]])
    pp_old <- plot(vs, deltas = dlt[[2]])
    expect_equal(all_layer_data(pp_new), all_layer_data(pp_old),
                 info = dlt[[1]])
    expect_identical(ggplot2::get_labs(pp_new)$y,
                     ggplot2::get_labs(pp_old)$y, info = dlt[[1]])
  }
  expect_error(plot(vs, deltas = "yes"),
               "`deltas` must be \"none\", \"all\", or \"uncertainty\"",
               fixed = TRUE)
  # one statistic: the strip on the left names it, as for more than one
  # statistic
  pp <- plot(vs)
  expect_identical(ggplot2::get_strip_labels(pp)$rows$statistic, "ELPD")
  expect_identical(pp$facet$params$switch, "y")
  expect_null(ggplot2::get_labs(pp)$y)
  expect_match(pp$labels$subtitle,
               "^Bars: 68.3% normal-approximation intervals($|\n)")
  pp <- plot(vs, deltas = "all")
  expect_identical(ggplot2::get_labs(pp)$y, "Difference vs. reference model")
  pp <- plot(vs, deltas = "uncertainty")
  expect_identical(ggplot2::get_labs(pp)$y,
                   "Bars: difference vs. reference model")
  pp <- plot(vs, deltas = "all", baseline = "best")
  expect_identical(ggplot2::get_labs(pp)$y, "Difference vs. best submodel")
  pp <- plot(vs, stats = "gmpd", deltas = "all")
  expect_identical(ggplot2::get_strip_labels(pp)$rows$statistic, "GMPD")
  expect_identical(ggplot2::get_labs(pp)$y, "Ratio vs. reference model")
  # more than one statistic: the strips on the left name them
  pp <- plot(vs, stats = c("elpd", "mlpd"), deltas = "all")
  expect_identical(ggplot2::get_strip_labels(pp)$rows$statistic,
                   c("ELPD", "MLPD"))
  expect_identical(ggplot2::get_labs(pp)$y, "Difference vs. reference model")
  expect_identical(pp$facet$params$switch, "y")
  pp <- plot(vs, stats = c("elpd", "gmpd"), deltas = "uncertainty")
  expect_identical(ggplot2::get_labs(pp)$y,
                   "Bars: difference (ratio for GMPD) vs. reference model")
  pp <- plot(vs, stats = c("elpd", "mlpd"))
  expect_null(ggplot2::get_labs(pp)$y)
  # `show_subtitle`:
  expect_null(plot(vs, show_subtitle = FALSE)$labels$subtitle)
  expect_error(plot(vs, show_subtitle = NA),
               "`show_subtitle` must be `TRUE` or `FALSE`, not `NA`.",
               fixed = TRUE)
})

test_that("mix_ink_paper() mixes the colors with the alpha channel", {
  # the same as "gray60" and "gray50":
  expect_identical(mix_ink_paper("black", "white", 0.6), "#999999")
  expect_identical(mix_ink_paper("black", "white", 0.5), "#7F7F7F")
  expect_identical(mix_ink_paper("white", "black", 0.3), "#B2B2B2")
  # a transparent `paper` (theme_void()) gives a transparent `ink`:
  expect_identical(mix_ink_paper("black", "#00000000", 0.6), "#00000066")
})

test_that("plot.vsel(): the colors and sizes follow the theme", {
  skip_if_not(run_vs)
  tstsetups <- kept_tst("vs", names(args_vs))
  skip_if(length(tstsetups) == 0, "no `vsel` object in the setup")
  vs <- get_vs(tstsetups[1])
  geom_idx <- function(pp, geom_cls) {
    which(vapply(pp$layers, function(l) inherits(l$geom, geom_cls),
                 logical(1)))
  }
  thm <- theme_grey(ink = "white", paper = "black") +
    theme(geom = element_geom(pointsize = 2, linewidth = 1))
  pp <- plot(vs, size_position = "primary_x_top") + thm
  ld_pt <- ggplot2::layer_data(pp, geom_idx(pp, "GeomPoint")[1])
  expect_identical(unique(ld_pt$colour), "white")
  expect_equal(unique(ld_pt$size), 4)
  expect_equal(unique(ggplot2::layer_data(
    pp, geom_idx(pp, "GeomLinerange")[1]
  )$linewidth), 2)
  # the submodel sizes above the x-axis: 30% `paper`
  txt_idx <- geom_idx(pp, "GeomText")
  expect_length(txt_idx, 1L)
  expect_identical(unique(ggplot2::layer_data(pp, txt_idx)$colour), "#B2B2B2")
  # the horizontal lines: the baseline model in `ink`, its `thres_elpd` line
  # (dark green) and the reference model line (dark red) fixed
  pp <- plot(vs, baseline = "best", thres_elpd = 2) + thm
  hl_cols <- vapply(geom_idx(pp, "GeomHline"), function(i) {
    unique(ggplot2::layer_data(pp, i)$colour)
  }, character(1))
  expect_true("white" %in% hl_cols)
  expect_true("darkgreen" %in% hl_cols)
  if (!inherits(vs$refmodel, "datafit")) {
    expect_true("darkred" %in% hl_cols)
    # the `thres_elpd` line of the reference model: 50% `paper`
    expect_true("#7F7F7F" %in% hl_cols)
  }
  # arguments `point_size` and `bar_thickness` override the theme:
  pp <- plot(vs, point_size = 5, bar_thickness = 3) + thm
  expect_equal(unique(ggplot2::layer_data(
    pp, geom_idx(pp, "GeomPoint")[1]
  )$size), 5)
  expect_equal(unique(ggplot2::layer_data(
    pp, geom_idx(pp, "GeomLinerange")[1]
  )$linewidth), 3)
  for (val in list(NA, 0, -1, Inf, "a")) {
    expect_error(plot(vs, point_size = val),
                 "`point_size` must be a number larger than 0 or `NULL`",
                 fixed = TRUE, info = deparse(val))
  }
  expect_error(plot(vs, bar_thickness = c(1, 2)),
               "`bar_thickness` must be a number larger than 0 or `NULL`",
               fixed = TRUE)
  # theme_grey() (base size 11) gives the earlier sizes:
  pp <- plot(vs) + theme_grey()
  expect_equal(unique(ggplot2::layer_data(
    pp, geom_idx(pp, "GeomPoint")[1]
  )$size), 3)
  expect_equal(unique(ggplot2::layer_data(
    pp, geom_idx(pp, "GeomLinerange")[1]
  )$linewidth), 1)
})

test_that("plot.vsel(): the strip text has the size of the y-axis title", {
  skip_if_not(run_vs)
  tstsetups <- kept_tst("vs", names(args_vs))
  skip_if(length(tstsetups) == 0, "no `vsel` object in the setup")
  vs <- get_vs(tstsetups[1])
  thms <- list(theme_grey(), theme_grey(base_size = 16))
  if (requireNamespace("bayesplot", quietly = TRUE)) {
    thms <- c(thms, list(bayesplot::theme_default()))
  }
  old_thm <- theme_get()
  on.exit(theme_set(old_thm), add = TRUE)
  for (thm in thms) {
    theme_set(thm)
    for (stats in list("elpd", c("elpd", "mlpd"))) {
      pp <- plot(vs, stats = stats)
      thm_pp <- theme_get() + pp$theme
      expect_equal(calc_element("strip.text.y.left", thm_pp)$size,
                   calc_element("axis.title.y.left", thm_pp)$size)
    }
  }
})

test_that("plot.vsel(): the y-axis titles give the scale (latent)", {
  skip_if_not(run_vs)
  tstsetups <- Filter(function(tstsetup) {
    get_vs(tstsetup)$refmodel$family$for_latent
  }, kept_tst("vs", names(args_vs)))
  skip_if(length(tstsetups) == 0, "no latent `vsel` object in the setup")
  vs <- get_vs(tstsetups[1])
  pp <- plot(vs, resp_oscale = FALSE)
  expect_identical(ggplot2::get_labs(pp)$y, "Latent scale")
  pp <- plot(vs, stats = c("elpd", "mlpd"), resp_oscale = FALSE)
  expect_identical(ggplot2::get_labs(pp)$y, "Latent scale")
  pp <- plot(vs, deltas = "uncertainty", resp_oscale = FALSE)
  expect_identical(ggplot2::get_labs(pp)$y,
                   "Bars: difference vs. reference model (latent scale)")
})

## show_fulldata_path ---------------------------------------------------

# The test setups with a LOO validated search (not K-fold CV, not
# `validate_search = FALSE`) whose names match `nloo_pattern`; without the
# latent and the augmented-data projection if `prj_pattern` is `NULL`, else
# those that match `prj_pattern`
cvvs_valsearch_tst <- function(nloo_pattern, prj_pattern = NULL) {
  tstsetups <- Filter(function(tstsetup) {
    args_i <- args_cvvs[[tstsetup]]
    !isFALSE(args_i$validate_search) && !identical(args_i$cv_method, "kfold")
  }, grep(nloo_pattern, names(args_cvvs), value = TRUE))
  if (is.null(prj_pattern)) {
    tstsetups[!grepl("\\.latent\\.|\\.augdat\\.", tstsetups)]
  } else {
    grep(prj_pattern, tstsetups, value = TRUE)
  }
}
# The layers that plot.vsel() adds for `show_fulldata_path = TRUE`:
# Only the layers of the results along the full-data predictor ranking are
# moved to the right (geom_text() has a position_nudge() with zero shift by
# default):
is_gray_layer <- function(layer) {
  inherits(layer$position, "PositionNudge") &&
    !isTRUE(all(layer$position$x == 0))
}
gray_layers <- function(pp) {
  Filter(is_gray_layer, pp$layers)
}
gray_point_idx <- function(pp) {
  which(vapply(pp$layers, function(layer) {
    is_gray_layer(layer) && inherits(layer$geom, "GeomPoint")
  }, logical(1)))
}
sum_diff <- function(lppd_list, lppd_bs = 0) {
  vapply(lppd_list, function(lppd) sum(lppd - lppd_bs), numeric(1))
}
alpha_plot <- 2 * pnorm(-1)
# The `cvvs` object of a test setup, computed again with `fulldata_path = TRUE`
# (kept in a cache environment):
cvvs_fd_cache <- new.env(parent = emptyenv())
get_cvvs_fd <- function(tstsetup) {
  if (is.null(cvvs_fd_cache[[tstsetup]])) {
    args_i <- args_cvvs[[tstsetup]]
    cvvs_fd_cache[[tstsetup]] <- suppressWarnings(do.call(cv_varsel, c(
      list(object = get_ref(args_i$tstsetup_ref), fulldata_path = TRUE),
      excl_nonargs(args_i)
    )))
  }
  cvvs_fd_cache[[tstsetup]]
}

test_that(paste("the LOO-CV results along the full-data predictor ranking",
                "re-use the results of the folds with the same ranking"), {
  skip_if_not(run_cvvs)
  tstsetups <- c(
    kept_tst("cvvs", cvvs_valsearch_tst("\\.default_nloo"), 2),
    kept_tst("cvvs", cvvs_valsearch_tst("\\.subsmpl"), 1)
  )
  skip_if(length(tstsetups) == 0)
  for (tstsetup in tstsetups) {
    cvvs <- get_cvvs_fd(tstsetup)
    fd <- cvvs$summaries_fulldata_path
    expect_false(is.null(fd), info = tstsetup)
    # the results with validated search do not change
    expect_equal(cvvs$summaries, get_cvvs(tstsetup)$summaries,
                 info = tstsetup)
    expect_null(get_cvvs(tstsetup)$summaries_fulldata_path, info = tstsetup)
    rk <- cvvs$predictor_ranking
    rk_cv <- cvvs$predictor_ranking_cv
    for (k in seq_along(fd$sub) - 1L) {
      info_k <- paste(tstsetup, "size", k)
      is_obs <- !is.na(cvvs$summaries$sub[[k + 1]]$lppd)
      # folds whose ranking starts with the set of the first `k` terms of `rk`
      is_same <- is_obs & vapply(seq_len(nrow(rk_cv)), function(i) {
        setequal(rk_cv[i, seq_len(k)], rk[seq_len(k)])
      }, logical(1))
      expect_identical(fd$sub[[k + 1]]$lppd[is_same],
                       cvvs$summaries$sub[[k + 1]]$lppd[is_same],
                       info = info_k)
      expect_identical(is.na(fd$sub[[k + 1]]$lppd), !is_obs, info = info_k)
      # the folds with other terms have other submodels
      is_other <- is_obs & !is_same
      if (any(is_other)) {
        expect_false(isTRUE(all.equal(
          fd$sub[[k + 1]]$lppd[is_other],
          cvvs$summaries$sub[[k + 1]]$lppd[is_other]
        )), info = info_k)
      }
    }
  }
})

test_that(paste("the LOO-CV results along the full-data predictor ranking",
                "work with `refit_prj = FALSE` and need a LOO validated",
                "search"), {
  skip_if_not(run_cvvs)
  tstsetups <- kept_tst("cvvs", cvvs_valsearch_tst("\\.default_nloo"), 1)
  skip_if(length(tstsetups) == 0)
  refm <- get_ref(args_cvvs[[tstsetups[1]]]$tstsetup_ref)
  args_cv <- list(refm, cv_method = "LOO", validate_search = TRUE,
                  nterms_max = 3, nclusters = 2, refit_prj = FALSE, seed = 5,
                  verbose = FALSE, fulldata_path = TRUE)
  # forward search: the projections with the draws of the fold-wise searches;
  # the sizes up to the first difference re-use the results of the fold
  cvvs_fw <- suppressWarnings(do.call(cv_varsel,
                                      c(args_cv, method = "forward")))
  fd <- cvvs_fw$summaries_fulldata_path
  expect_false(is.null(fd))
  rk_cv <- cvvs_fw$predictor_ranking_cv
  # some folds project the submodels along the full-data ranking
  expect_gt(n_perf_eval_loo(cvvs_fw), nrow(rk_cv))
  for (k in seq_along(fd$sub) - 1L) {
    is_same <- vapply(seq_len(nrow(rk_cv)), function(i) {
      setequal(rk_cv[i, seq_len(k)], cvvs_fw$predictor_ranking[seq_len(k)])
    }, logical(1))
    expect_identical(fd$sub[[k + 1]]$lppd[is_same],
                     cvvs_fw$summaries$sub[[k + 1]]$lppd[is_same],
                     info = paste("size", k))
    expect_false(anyNA(fd$sub[[k + 1]]$lppd), info = paste("size", k))
  }
  # L1 search: its submodels are not projections, so there are no results
  warns_l1 <- capture_warnings(
    cvvs_l1 <- do.call(cv_varsel, c(args_cv, method = "L1"))
  )
  expect_true(any(grepl("`fulldata_path = TRUE` has no effect", warns_l1,
                        fixed = TRUE)))
  expect_null(cvvs_l1$summaries_fulldata_path)
  # without `fulldata_path = TRUE`: no results, the same validated results
  args_cv$fulldata_path <- NULL
  cvvs_off <- suppressWarnings(do.call(cv_varsel,
                                       c(args_cv, method = "forward")))
  expect_null(cvvs_off$summaries_fulldata_path)
  expect_equal(cvvs_off$summaries, cvvs_fw$summaries)
  # `fulldata_path = TRUE` needs a LOO validated search
  expect_error(cv_varsel(refm, validate_search = FALSE, fulldata_path = TRUE,
                         nterms_max = 2, verbose = FALSE),
               "needs `cv_method = \"LOO\"` and `validate_search = TRUE`",
               fixed = TRUE)
  expect_error(cv_varsel(refm, fulldata_path = NA),
               "must be `TRUE` or `FALSE`", fixed = TRUE)
})

test_that(paste("the LOO-CV results along the full-data predictor ranking",
                "equal a LOO validated search with this ranking in each fold"), {
  skip_if_not(run_cvvs)
  tstsetups <- kept_tst("cvvs", cvvs_valsearch_tst("\\.default_nloo"), 1)
  skip_if(length(tstsetups) == 0)
  refm <- get_ref(args_cvvs[[tstsetups[1]]]$tstsetup_ref)
  # thinned projected draws, so that the projections do not depend on the
  # state of the random number generator
  args_cv <- list(refm, cv_method = "LOO", validate_search = TRUE,
                  nterms_max = 3, nclusters = 2, ndraws_pred = 10,
                  nclusters_pred = NULL, seed = 5, verbose = FALSE,
                  fulldata_path = TRUE)
  cvvs <- suppressWarnings(do.call(cv_varsel, args_cv))
  # some folds have another ranking, so some results are not re-used
  expect_gt(n_perf_eval_loo(cvvs), nrow(cvvs$predictor_ranking_cv))
  # the same LOO validated search, with the full-data predictor ranking as
  # the ranking of each fold (the fold-wise rankings are re-used)
  cvvs_rk <- cvvs
  cvvs_rk$predictor_ranking_cv[] <- rep(cvvs$predictor_ranking,
                                        each = nrow(cvvs$predictor_ranking_cv))
  cvvs_fd <- suppressWarnings(cv_varsel(
    cvvs_rk, ndraws_pred = 10, nclusters_pred = NULL, seed = 5,
    verbose = FALSE, fulldata_path = TRUE
  ))
  expect_equal(cvvs$summaries_fulldata_path$sub, cvvs_fd$summaries$sub)
  # with the same ranking in each fold, both results are the same
  expect_identical(cvvs_fd$summaries_fulldata_path$sub, cvvs_fd$summaries$sub)
})

test_that(paste("the LOO-CV results along the full-data predictor ranking",
                "are tabulated and plotted with `show_fulldata_path = TRUE`"), {
  skip_if_not(run_cvvs)
  tstsetups <- c(
    kept_tst("cvvs", cvvs_valsearch_tst("\\.default_nloo"), 2),
    kept_tst("cvvs", cvvs_valsearch_tst("\\.subsmpl"), 1)
  )
  skip_if(length(tstsetups) == 0)
  for (tstsetup in tstsetups) {
    cvvs <- get_cvvs_fd(tstsetup)
    subsmpl <- isTRUE(cvvs$nloo < cvvs$refmodel$nobs)
    lppd_ref <- cvvs$summaries$ref$lppd
    lppd_fd <- lapply(cvvs$summaries_fulldata_path$sub, "[[", "lppd")

    # .tabulate_stats() (`alpha` as in plot.vsel())
    tab_v <- .tabulate_stats(cvvs, "elpd", alpha = alpha_plot)
    tab_fd <- .tabulate_stats(cvvs, "elpd", alpha = alpha_plot,
                              fulldata_path = TRUE)
    is_sub <- tab_fd$size != Inf
    expect_identical(tab_fd[!is_sub, ], tab_v[tab_v$size == Inf, ],
                     info = tstsetup)
    expect_true(all(is.finite(tab_fd$value[is_sub])), info = tstsetup)
    if (!subsmpl) {
      expect_equal(tab_fd$value[is_sub], sum_diff(lppd_fd), info = tstsetup)
      expect_equal(tab_fd$se[is_sub],
                   vapply(lppd_fd, function(lppd) {
                     sd(lppd) * sqrt(length(lppd))
                   }, numeric(1)), info = tstsetup)
      expect_equal(tab_fd$diff[is_sub], sum_diff(lppd_fd, lppd_ref),
                   info = tstsetup)
      # the baseline of a finite size is the submodel with validated search
      tab_fd_bs <- .tabulate_stats(cvvs, "elpd", nfeat_baseline = 1,
                                   fulldata_path = TRUE)
      expect_equal(tab_fd_bs$value[tab_fd_bs$size != Inf],
                   sum_diff(lppd_fd, cvvs$summaries$sub[[2]]$lppd),
                   info = tstsetup)
    }

    # plot.vsel(): three gray layers with these results
    for (deltas in list(FALSE, TRUE, "mixed")) {
      info_d <- paste(tstsetup, format(deltas))
      pp0 <- plot(cvvs, deltas = deltas)
      pp <- plot(cvvs, deltas = deltas, show_fulldata_path = TRUE)
      expect_s3_class(pp, c("gg", "ggplot"))
      expect_length(pp$layers, length(pp0$layers) + 3L)
      expect_length(gray_layers(pp0), 0L)
      expect_length(gray_layers(pp), 3L)
      dat_gray <- pp$layers[[gray_point_idx(pp)]]$data
      tab_exp <- tab_fd[is_sub, ]
      if (isTRUE(deltas)) {
        tab_exp$value <- tab_exp$diff
      }
      expect_equal(dat_gray$value, tab_exp$value, info = info_d)
      if (identical(deltas, "mixed")) {
        expect_equal(dat_gray$lq, tab_exp$diff.lq + tab_v$value[!is_sub],
                     info = info_d)
      }
      # the x limits keep the moved gray points
      expect_no_warning(ld <- ggplot2::layer_data(pp, gray_point_idx(pp)))
      expect_equal(ld$x, tab_exp$size + 0.2, info = info_d)
      expect_false(anyNA(ld$y), info = info_d)
      expect_match(pp$labels$subtitle,
                   "Gray triangles: full-data ranking, LOO-CV in the folds",
                   fixed = TRUE)
      expect_no_match(pp0$labels$subtitle, "Gray", fixed = TRUE)
    }
  }
})

test_that(paste("by default, `show_fulldata_path = TRUE` shows the fast",
                "PSIS-LOO CV results along the full-data search path"), {
  skip_if_not(run_cvvs)
  tstsetups <- c(
    kept_tst("cvvs", cvvs_valsearch_tst("\\.default_nloo"), 1),
    kept_tst("cvvs", cvvs_valsearch_tst("\\.subsmpl"), 1)
  )
  skip_if(length(tstsetups) == 0)
  for (tstsetup in tstsetups) {
    cvvs <- get_cvvs(tstsetup)
    expect_null(cvvs$summaries_fulldata_path, info = tstsetup)
    # the fast results have all observations, also with subsampled LOO-CV
    lppd_fast <- lapply(cvvs$summaries_fast$sub, "[[", "lppd")
    expect_false(anyNA(unlist(lppd_fast)), info = tstsetup)
    tab_fd <- .tabulate_stats(cvvs, "elpd", alpha = alpha_plot,
                              fulldata_path = TRUE)
    is_sub <- tab_fd$size != Inf
    expect_equal(tab_fd$value[is_sub], sum_diff(lppd_fast), info = tstsetup)
    expect_equal(tab_fd$se[is_sub],
                 vapply(lppd_fast, function(lppd) {
                   sd(lppd) * sqrt(length(lppd))
                 }, numeric(1)), info = tstsetup)
    pp <- plot(cvvs, deltas = TRUE, show_fulldata_path = TRUE)
    expect_length(gray_layers(pp), 3L)
    # the gray: 60% `paper`
    expect_identical(
      unique(ggplot2::layer_data(
        pp + theme_grey(ink = "white", paper = "black"), gray_point_idx(pp)
      )$colour),
      "#666666", info = tstsetup
    )
    expect_equal(pp$layers[[gray_point_idx(pp)]]$data$value,
                 tab_fd$diff[is_sub], info = tstsetup)
    # the subtitle names the triangles:
    expect_identical(pp$layers[[gray_point_idx(pp)]]$aes_params$shape, 17,
                     info = tstsetup)
    expect_match(pp$labels$subtitle,
                 "Gray triangles: full-data ranking, PSIS-LOO, one projection",
                 fixed = TRUE)
  }
  # `fulldata_path` is an argument of cv_varsel(); in plot.vsel() and
  # summary.vsel(), it would replace the results with validated search
  msg_fd <- "has no argument `fulldata_path`, which is an argument of"
  expect_error(plot(cvvs, fulldata_path = TRUE), msg_fd, fixed = TRUE)
  expect_error(summary(cvvs, fulldata_path = TRUE), msg_fd, fixed = TRUE)
})

test_that(paste("`show_fulldata_path = TRUE` works with the other",
                "plot.vsel() options"), {
  skip_if_not(run_cvvs)
  tstsetups <- kept_tst("cvvs", cvvs_valsearch_tst("\\.default_nloo"), 1)
  skip_if(length(tstsetups) == 0)
  cvvs <- get_cvvs_fd(tstsetups[1])
  args_list <- list(
    list(size_position = "primary_x_bottom"),
    list(size_position = "secondary_x"),
    list(ranking_nterms_max = NA, size_position = "primary_x_bottom"),
    list(ranking_colored = TRUE, show_cv_proportions = TRUE),
    list(stats = c("elpd", "rmse")),
    list(baseline = "best", deltas = TRUE),
    list(baseline = "best", deltas = "mixed"),
    list(nterms_max = 1)
  )
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    args_list <- c(args_list, list(list(ranking_repel = "text")))
  }
  lppd_fd <- lapply(cvvs$summaries_fulldata_path$sub, "[[", "lppd")
  for (args_i in args_list) {
    info_i <- paste(deparse(args_i), collapse = "")
    pp <- do.call(plot, c(list(cvvs, show_fulldata_path = TRUE), args_i))
    expect_length(gray_layers(pp), 3L)
    expect_no_warning(ld <- ggplot2::layer_data(pp, gray_point_idx(pp)))
    expect_false(anyNA(ld$x), info = info_i)
    expect_false(anyNA(ld$y), info = info_i)
    nterms_i <- if (is.null(args_i$nterms_max)) {
      length(lppd_fd) - 1L
    } else {
      args_i$nterms_max
    }
    expect_equal(sort(unique(ld$x)), seq(0, nterms_i) + 0.2, info = info_i)
    if (identical(args_i$baseline, "best") && isTRUE(args_i$deltas)) {
      # differences to the best submodel with validated search
      nfeat_bs <- get_nfeat_baseline(cvvs, "best", "elpd")
      expect_equal(pp$layers[[gray_point_idx(pp)]]$data$value,
                   sum_diff(lppd_fd, cvvs$summaries$sub[[nfeat_bs + 1]]$lppd),
                   info = info_i)
    }
  }
})

test_that("`show_fulldata_path = TRUE` works for the latent projection", {
  skip_on_cran()
  # (The test setups have no LOO validated search for the latent projection.)
  set.seed(4127)
  n <- 30
  S <- 40
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
                    x4 = rnorm(n))
  dat$y <- rbinom(n, 1, plogis(0.5 * dat$x1 - 0.45 * dat$x2 + 0.3 * dat$x3))
  fit <- list(beta = c(0, 0.5, -0.45, 0.3, 0) +
                matrix(rnorm(5 * S, sd = 0.1), 5), data = dat)
  ref_lat <- suppressWarnings(init_refmodel(
    fit, data = dat, formula = y ~ x1 + x2 + x3 + x4, family = binomial(),
    ref_predfun = function(fit, newdata = NULL) {
      model.matrix(~ x1 + x2 + x3 + x4, newdata %||% fit$data) %*% fit$beta
    },
    dis = rep(1, S), latent = TRUE
  ))
  cvvs <- suppressMessages(suppressWarnings(cv_varsel(
    ref_lat, cv_method = "LOO", validate_search = TRUE, nterms_max = 3,
    nclusters = 3, ndraws_pred = 20, seed = 5, verbose = FALSE,
    fulldata_path = TRUE
  )))
  # some folds project the submodels along the full-data ranking
  expect_gt(n_perf_eval_loo(cvvs), nrow(cvvs$predictor_ranking_cv))
  fd <- cvvs$summaries_fulldata_path
  expect_false(is.null(fd$sub[[1]]$oscale))
  for (r_oscale in c(TRUE, FALSE)) {
    info_i <- paste("resp_oscale:", r_oscale)
    tab_fd <- suppressMessages(.tabulate_stats(
      cvvs, "elpd", alpha = alpha_plot, resp_oscale = r_oscale,
      fulldata_path = TRUE
    ))
    lppd_fd <- lapply(fd$sub, function(smmry) {
      if (r_oscale) smmry$oscale$lppd else smmry$lppd
    })
    expect_equal(tab_fd$value[tab_fd$size != Inf], sum_diff(lppd_fd),
                 info = info_i)
    expect_false(anyNA(tab_fd$value), info = info_i)
    pp <- suppressMessages(plot(cvvs, resp_oscale = r_oscale,
                                show_fulldata_path = TRUE))
    expect_equal(pp$layers[[gray_point_idx(pp)]]$data$value,
                 tab_fd$value[tab_fd$size != Inf], info = info_i)
  }
  # the fast PSIS-LOO source on the response scale
  cvvs_ps <- cvvs
  cvvs_ps$summaries_fulldata_path <- NULL
  tab_ps <- .tabulate_stats(cvvs_ps, "elpd", alpha = alpha_plot,
                            fulldata_path = TRUE)
  expect_equal(tab_ps$value[tab_ps$size != Inf],
               sum_diff(lapply(cvvs$summaries_fast$sub, function(smmry) {
                 smmry$oscale$lppd
               })))
})

test_that(paste("`show_fulldata_path = TRUE` fails without LOO-CV results",
                "along the full-data predictor ranking"), {
  skip_if_not(run_vs)
  objs <- list()
  for (tstsetup in kept_tst("vs", names(args_vs), 1)) {
    objs[[tstsetup]] <- get_vs(tstsetup)
  }
  if (run_cvvs) {
    is_kfold <- vapply(args_cvvs, function(args_i) {
      identical(args_i$cv_method, "kfold")
    }, logical(1))
    is_nonval <- vapply(args_cvvs, function(args_i) {
      isFALSE(args_i$validate_search)
    }, logical(1))
    for (tstsetup in c(kept_tst("cvvs", names(args_cvvs)[is_kfold], 1),
                       kept_tst("cvvs", names(args_cvvs)[is_nonval &
                                                            !is_kfold], 1))) {
      objs[[tstsetup]] <- get_cvvs(tstsetup)
    }
  }
  skip_if(length(objs) == 0)
  for (nm in names(objs)) {
    obj <- objs[[nm]]
    expect_null(obj$summaries_fulldata_path, info = nm)
    expect_error(plot(obj, show_fulldata_path = TRUE),
                 "needs the results of the submodels along the",
                 fixed = TRUE, info = nm)
    expect_error(.tabulate_stats(obj, "elpd", fulldata_path = TRUE),
                 "has no results for the submodels along the", fixed = TRUE,
                 info = nm)
    # the global option alone gives the plot without these results
    pp <- withr::with_options(
      list(projpred.plot_vsel_show_fulldata_path = TRUE),
      suppressMessages(plot(obj))
    )
    expect_length(gray_layers(pp), 0L)
  }
  expect_error(plot(objs[[1]], show_fulldata_path = NA),
               "must be `TRUE` or `FALSE`", fixed = TRUE)
})
