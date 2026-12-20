# Plot predictive performance

This is the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
method for `vsel` objects (returned by
[`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md) or
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)).
It visualizes the predictive performance of the reference model
(possibly also that of some other "baseline" model) and that of the
submodels along the full-data predictor ranking. With
`show_cv_proportions = TRUE`, the plot also gives basic information
about the (CV) variability in the ranking of the predictors (if
available; inferred from
[`cv_proportions()`](https://mc-stan.org/projpred/dev/reference/cv_proportions.md)).
For a tabular representation, see
[`summary.vsel()`](https://mc-stan.org/projpred/dev/reference/summary.vsel.md)
and
[`performances()`](https://mc-stan.org/projpred/dev/reference/performances.md).

## Usage

``` r
# S3 method for class 'vsel'
plot(
  x,
  nterms_max = NULL,
  stats = "elpd",
  deltas = "none",
  alpha = 2 * pnorm(-1),
  baseline = if (!inherits(x$refmodel, "datafit")) "ref" else "best",
  thres_elpd = NA,
  resp_oscale = TRUE,
  point_size = getOption("projpred.plot_vsel_point_size", NULL),
  bar_thickness = getOption("projpred.plot_vsel_bar_thickness", NULL),
  ranking_nterms_max = getOption("projpred.plot_vsel_ranking_nterms_max", NULL),
  ranking_abbreviate = getOption("projpred.plot_vsel_ranking_abbreviate", FALSE),
  ranking_abbreviate_args = getOption("projpred.plot_vsel_ranking_abbreviate_args",
    list()),
  ranking_repel = getOption("projpred.plot_vsel_ranking_repel", NULL),
  ranking_repel_args = getOption("projpred.plot_vsel_ranking_repel_args", list()),
  ranking_colored = getOption("projpred.plot_vsel_ranking_colored", FALSE),
  show_cv_proportions = getOption("projpred.plot_vsel_show_cv_proportions", FALSE),
  cumulate = FALSE,
  text_angle = getOption("projpred.plot_vsel_text_angle", 45),
  size_position = getOption("projpred.plot_vsel_size_position", "primary_x_top"),
  show_fulldata_path = getOption("projpred.plot_vsel_show_fulldata_path", FALSE),
  show_subtitle = getOption("projpred.plot_vsel_show_subtitle", TRUE),
  ...
)
```

## Arguments

- x:

  An object of class `vsel` (returned by
  [`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md) or
  [`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)).

- nterms_max:

  Maximum submodel size (number of predictor terms) for which the
  performance statistics are calculated. Using `NULL` is effectively the
  same as `length(ranking(object)$fulldata)`. Note that `nterms_max`
  does not count the intercept, so use `nterms_max = 0` for the
  intercept-only model. For `plot.vsel()`, `nterms_max` must be at least
  `1`.

- stats:

  One or more character strings (or
  [`custom_stat()`](https://mc-stan.org/projpred/dev/reference/custom_stat.md)
  objects, see below) determining which performance statistics (i.e.,
  utilities or losses) to estimate based on the observations in the
  evaluation (or "test") set (in case of cross-validation, these are all
  observations because they are partitioned into multiple test sets; in
  case of
  [`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md)
  with `d_test = NULL`, these are again all observations because the
  test set is the same as the training set). Available statistics are:

  - `"elpd"`: expected log (pointwise) predictive density (for a new
    dataset) (ELPD). Estimated by the sum of the observation-specific
    log predictive density values (with each of these predictive density
    values being a—possibly weighted—average across the parameter
    draws). For the corresponding uncertainty interval, a normal
    approximation is used.

  - `"mlpd"`: mean log predictive density (MLPD), that is, the ELPD
    divided by the number of observations. For the corresponding
    uncertainty interval, a normal approximation is used.

  - `"gmpd"`: geometric mean predictive density (GMPD), that is,
    [`exp()`](https://rdrr.io/r/base/Log.html) of the MLPD. The GMPD is
    especially helpful for discrete response families (because there,
    the GMPD is bounded by zero and one). For the corresponding standard
    error, the delta method is used. The corresponding uncertainty
    interval type is "exponentiated normal approximation" because the
    uncertainty interval bounds are the exponentiated uncertainty
    interval bounds of the MLPD.

  - `"mse"`: mean squared error (only available in the situations
    mentioned in section "Details" below). For the corresponding
    uncertainty interval, a log-normal approximation is used if
    `deltas = "none"` and a normal approximation is used if
    `deltas = "all"` (or `"uncertainty"` in `plot.vsel()`).

  - `"rmse"`: root mean squared error (only available in the situations
    mentioned in section "Details" below). For the corresponding
    standard error, the delta method is used. For the corresponding
    uncertainty interval, a log-normal approximation is used if
    `deltas = "none"` and a normal approximation is used if
    `deltas = "all"` (or `"uncertainty"` in `plot.vsel()`).

  - `"R2"`: R-squared, i.e., coefficient of determination (only
    available in the situations mentioned in section "Details" below).
    For the corresponding standard error, the delta method is used. For
    the corresponding uncertainty interval, a normal approximation is
    used.

  - `"acc"` (or its alias, `"pctcorr"`): classification accuracy (only
    available in the situations mentioned in section "Details" below).
    By "classification accuracy", we mean the proportion of correctly
    classified observations. For this, the response category ("class")
    with highest probability (the probabilities are model-based) is
    taken as the prediction ("classification") for an observation. For
    the corresponding uncertainty interval, a logit-normal approximation
    is used if `deltas = "none"`. The standard error on the logit scale
    comes from the delta method. A normal approximation is used if
    `deltas = "all"` (or `"uncertainty"` in `plot.vsel()`). It is also
    used if `deltas = "none"` and the estimate is not strictly between 0
    and 1 (an estimate outside of \[0, 1\] is possible with subsampled
    LOO-CV).

  - `"auc"`: area under the ROC curve (only available in the situations
    mentioned in section "Details" below). For the corresponding
    standard error and lower and upper uncertainty interval bounds,
    bootstrapping is used. Not supported in case of subsampled LOO-CV
    (see argument `nloo` of
    [`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)).

  For a user-defined statistic, use
  [`custom_stat()`](https://mc-stan.org/projpred/dev/reference/custom_stat.md).
  `stats` then takes one
  [`custom_stat()`](https://mc-stan.org/projpred/dev/reference/custom_stat.md)
  object, or a `list` of single character strings (built-in statistics)
  and
  [`custom_stat()`](https://mc-stan.org/projpred/dev/reference/custom_stat.md)
  objects, for example `stats = list("elpd", custom_stat(...))`.

- deltas:

  A single character string: `"none"`, `"all"`, or `"uncertainty"`. If
  `"none"`, the submodel performance statistics are plotted on their
  actual scale and the uncertainty bars match this scale. If `"all"`,
  the submodel statistics are plotted relatively to the baseline model
  (see argument `baseline`) and the uncertainty bars match this scale.
  For the GMPD, the term "relatively" refers to the *ratio* vs. the
  baseline model (i.e., the submodel statistic divided by the baseline
  model statistic). For all other `stats`, "relatively" refers to the
  *difference* from the baseline model (i.e., the submodel statistic
  minus the baseline model statistic). If `"uncertainty"`, the
  `deltas = "none"` point estimates are combined with the uncertainty
  bars from the `deltas = "all"` plot. The older values `FALSE`, `TRUE`,
  and `"mixed"` are still accepted and correspond to `"none"`, `"all"`,
  and `"uncertainty"`, respectively.

- alpha:

  A single number larger than 0 and smaller than 1, determining the
  (nominal) coverage `1 - alpha` of the uncertainty intervals. For
  example, in case of a normal-approximation uncertainty interval,
  `alpha = 2 * pnorm(-1)` corresponds to a uncertainty interval
  stretching by one standard error on either side of the point estimate.

- baseline:

  For
  [`summary.vsel()`](https://mc-stan.org/projpred/dev/reference/summary.vsel.md):
  Only relevant if `deltas = "all"`. For `plot.vsel()`: Always relevant.
  Either `"ref"` or `"best"`, indicating whether the baseline is the
  reference model or the best submodel found (in terms of `stats[1]`),
  respectively. In case of subsampled LOO-CV, `baseline = "best"` is not
  supported.

- thres_elpd:

  Only relevant if `any(stats %in% c("elpd", "mlpd", "gmpd"))`. The
  threshold for the ELPD difference (taking the submodel's ELPD minus
  the baseline model's ELPD) above which the submodel's ELPD is
  considered to be close enough to the baseline model's ELPD. An
  equivalent rule is applied in case of the MLPD and the GMPD. See
  [`suggest_size()`](https://mc-stan.org/projpred/dev/reference/suggest_size.md)
  for a formalization. Supplying `NA` deactivates this.

- resp_oscale:

  Only relevant for the latent projection. A single logical value
  indicating whether to calculate the performance statistics on the
  original response scale (`TRUE`) or on latent scale (`FALSE`).

- point_size:

  `NULL` or a single number larger than 0. If numeric, it is passed to
  argument `size` of
  [`ggplot2::geom_point()`](https://ggplot2.tidyverse.org/reference/geom_point.html)
  and controls the size of the points. If `NULL` (the default if global
  option `projpred.plot_vsel_point_size` is not set), the size is twice
  the `pointsize` of the theme (see section "Theming" below).

- bar_thickness:

  `NULL` or a single number larger than 0. If numeric, it is passed to
  argument `linewidth` of
  [`ggplot2::geom_linerange()`](https://ggplot2.tidyverse.org/reference/geom_linerange.html)
  and controls the thickness of the uncertainty bars. If `NULL` (the
  default if global option `projpred.plot_vsel_bar_thickness` is not
  set), the thickness is twice the `linewidth` of the theme (see section
  "Theming" below).

- ranking_nterms_max:

  Maximum submodel size (number of predictor terms) for which the
  predictor names and (with `show_cv_proportions = TRUE`) the
  corresponding ranking proportions are added on the x-axis. Using
  `NULL` is effectively the same as using `nterms_max`. Using `NA`
  causes the predictor names and the corresponding ranking proportions
  to be omitted, which requires `size_position = "primary_x_bottom"`.
  Note that `ranking_nterms_max` does not count the intercept, so
  `ranking_nterms_max = 1` corresponds to the submodel consisting of the
  first (non-intercept) predictor term.

- ranking_abbreviate:

  A single logical value indicating whether the predictor names in the
  full-data predictor ranking should be abbreviated by
  [`abbreviate()`](https://rdrr.io/r/base/abbreviate.html) (`TRUE`) or
  not (`FALSE`). See also argument `ranking_abbreviate_args` and section
  "Value".

- ranking_abbreviate_args:

  A `list` of arguments (except for `names.arg`) to be passed to
  [`abbreviate()`](https://rdrr.io/r/base/abbreviate.html) in case of
  `ranking_abbreviate = TRUE`.

- ranking_repel:

  Either `NULL`, `"text"`, or `"label"`. By `NULL`, the full-data
  predictor ranking and the corresponding ranking proportions (if shown,
  see argument `show_cv_proportions`) are placed below the x-axis. By
  `"text"` or `"label"`, they are placed within the plotting area, using
  [`ggrepel::geom_text_repel()`](https://ggrepel.slowkow.com/reference/geom_text_repel.html)
  or
  [`ggrepel::geom_label_repel()`](https://ggrepel.slowkow.com/reference/geom_text_repel.html),
  respectively. See also argument `ranking_repel_args`.

- ranking_repel_args:

  A `list` of arguments (except for `mapping`) to be passed to
  [`ggrepel::geom_text_repel()`](https://ggrepel.slowkow.com/reference/geom_text_repel.html)
  or
  [`ggrepel::geom_label_repel()`](https://ggrepel.slowkow.com/reference/geom_text_repel.html)
  in case of `ranking_repel = "text"` or `ranking_repel = "label"`,
  respectively.

- ranking_colored:

  A single logical value indicating whether the points and the
  uncertainty bars should be gradient-colored according to the CV
  ranking proportions (`TRUE`, currently only works if
  `show_cv_proportions` is `TRUE` as well) or not (`FALSE`). The CV
  ranking proportions may be cumulated (see argument `cumulate`). Note
  that the point and the uncertainty bar at submodel size 0 (i.e., at
  the intercept-only model) are always colored in gray because the
  intercept is forced to be selected before any predictors are selected
  (in other words, the reason is that for submodel size 0, the question
  of variability across CV folds is not appropriate in the first place).

- show_cv_proportions:

  A single logical value indicating whether the CV ranking proportions
  (see
  [`cv_proportions()`](https://mc-stan.org/projpred/dev/reference/cv_proportions.md))
  should be displayed (`TRUE`) or not (`FALSE`, the default if global
  option `projpred.plot_vsel_show_cv_proportions` is not set). If `TRUE`
  and if fold-wise predictor rankings exist (see
  [`cv_proportions()`](https://mc-stan.org/projpred/dev/reference/cv_proportions.md)),
  the label of each predictor term from the full-data predictor ranking
  also gives the proportion of CV folds whose predictor ranking has this
  term at the same position as the full-data predictor ranking (or, with
  `cumulate = TRUE`, at this position or earlier). See argument
  `ranking_repel` for the place of these labels.

- cumulate:

  Only relevant if `show_cv_proportions` is `TRUE`. Passed to argument
  `cumulate` of
  [`cv_proportions()`](https://mc-stan.org/projpred/dev/reference/cv_proportions.md).
  Affects the ranking proportions in the predictor labels and, with
  `ranking_colored = TRUE`, the colors.

- text_angle:

  Passed to argument `angle` of
  [`ggplot2::element_text()`](https://ggplot2.tidyverse.org/reference/element.html)
  for the x-axis tick labels. Note that the default of argument `angle`
  in
  [`ggplot2::element_text()`](https://ggplot2.tidyverse.org/reference/element.html)
  is `NULL` (which implies no rotation) whereas we use a default of
  `text_angle = 45` here. If `text_angle > 0` (`< 0`), the x-axis text
  is automatically right-aligned (left-aligned). If
  `-90 < text_angle && text_angle < 90 && text_angle != 0`, the x-axis
  text is also top-aligned. When controlling `text_angle` via global
  option `projpred.plot_vsel_text_angle`, keep in mind that a global
  option set to `NULL` is treated like an unset global option, so
  `options(projpred.plot_vsel_text_angle = NULL)` would result in
  `text_angle = 45`, not `text_angle = 0`.

- size_position:

  A single character string specifying the position of the submodel
  sizes. Either `"primary_x_bottom"` for including them in the x-axis
  tick labels, `"primary_x_top"` for putting them above the x-axis (the
  current default), or `"secondary_x"` for putting them into a secondary
  x-axis. Currently, `"primary_x_top"` and `"secondary_x"` may not be
  combined with `ranking_nterms_max = NA` (i.e., only
  `"primary_x_bottom"` works with `ranking_nterms_max = NA`).

- show_fulldata_path:

  A single logical value. If `TRUE`, the plot also shows (as gray
  triangles, moved slightly to the right) the LOO CV results of the
  submodels along the full-data predictor ranking. Only for
  [`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
  output with `cv_method = "LOO"` and `validate_search = TRUE`. See
  section "Search overfit" below.

- show_subtitle:

  A single logical value. If `TRUE` (the default if global option
  `projpred.plot_vsel_show_subtitle` is not set), the subtitle of the
  plot explains the plot elements: the uncertainty bars, the open
  circle, and the gray triangles. If `FALSE`, the plot has no subtitle,
  for example when a figure caption explains these elements.

- ...:

  Arguments passed to the internal function which is used for
  bootstrapping (if applicable; see argument `stats`). Currently,
  relevant arguments are `B` (the number of bootstrap samples,
  defaulting to `2000`) and `seed` (see
  [`set.seed()`](https://rdrr.io/r/base/Random.html), but defaulting to
  `NA` so that [`set.seed()`](https://rdrr.io/r/base/Random.html) is not
  called within that function at all). Other arguments give a warning.

## Value

A ggplot2 plotting object (of class `gg` and `ggplot`). If
`ranking_abbreviate` is `TRUE`, the output of
[`abbreviate()`](https://rdrr.io/r/base/abbreviate.html) is stored in an
attribute called `projpred_ranking_abbreviated` (to allow the
abbreviations to be easily mapped back to the original predictor names).

## Details

The `stats` options `"mse"`, `"rmse"`, and `"R2"` are only available
for:

- the traditional projection,

- the latent projection with `resp_oscale = FALSE`,

- the latent projection with `resp_oscale = TRUE` in combination with
  `<refmodel>$family$cats` being `NULL`, except for a reference model of
  family `cox` (see below).

The `stats` option `"acc"` (= `"pctcorr"`) is only available for:

- the [`binomial()`](https://rdrr.io/r/stats/family.html) family in case
  of the traditional projection,

- all families in case of the augmented-data projection,

- the [`binomial()`](https://rdrr.io/r/stats/family.html) family (on the
  original response scale) in case of the latent projection with
  `resp_oscale = TRUE` in combination with `<refmodel>$family$cats`
  being `NULL`,

- all families (on the original response scale) in case of the latent
  projection with `resp_oscale = TRUE` in combination with
  `<refmodel>$family$cats` being not `NULL`.

The `stats` option `"auc"` is only available for:

- the [`binomial()`](https://rdrr.io/r/stats/family.html) family in case
  of the traditional projection,

- the [`binomial()`](https://rdrr.io/r/stats/family.html) family (on the
  original response scale) in case of the latent projection with
  `resp_oscale = TRUE` in combination with `<refmodel>$family$cats`
  being `NULL`.

Note that the `stats` option `"auc"` is not supported in case of
subsampled LOO-CV (see argument `nloo` of
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)).

For a reference model of family `cox` (for example from brms), the
latent projection with `resp_oscale = TRUE` allows only the `stats`
options `"elpd"`, `"mlpd"`, and `"gmpd"`, as well as custom performance
statistics.

## Y-axis titles

The facet strips on the left name the statistics (for example, "MLPD"),
also for one statistic, so that the names have the same size in all
plots. The y-axis title gives the rest. With `deltas = "all"`, it says
"Difference vs." (or "Ratio vs." for the GMPD) and names the baseline
model. With `deltas = "uncertainty"`, it says that the bars show the
difference (ratio for the GMPD) vs. the baseline model. In the latent
projection, it also gives the scale (see argument `resp_oscale`). With
`deltas = "none"` and without the latent projection, the plot has no
y-axis title.

## Theming

The plot takes its colors and sizes from the `geom` element of the
ggplot2 theme (see
[`ggplot2::element_geom()`](https://ggplot2.tidyverse.org/reference/element.html)),
so a theme change also changes the plot. For example,
`theme_grey(ink = "white", paper = "black")` gives a dark plot. The
theme fields are:

- `colour` (or, if it is not set, `ink`): the points, the lines, the
  uncertainty bars, the dotted line of the baseline model, and the
  labels of `ranking_repel`. With `ranking_colored = TRUE`, the color
  scale of the CV ranking proportions gives the color of the points and
  the uncertainty bars. The gray elements (the results along the
  full-data predictor ranking, the line of `thres_elpd`, and the
  submodel sizes above the x-axis) are mixtures of this color and
  `paper`.

- `pointsize` and `linewidth`: the size of the points and the thickness
  of the uncertainty bars (twice the theme value), unless `point_size`
  or `bar_thickness` are given.

- `fontsize`: the submodel sizes above the x-axis (70% of the theme
  value).

The reference model line (dark red) and the line of `thres_elpd` for the
baseline model (dark green) have fixed colors. The plot sets the theme
elements `strip.placement`, `strip.background.y`, and
`strip.text.y.left`, so the facet strips on the left look like y-axis
titles. The strip text gets the size of the y-axis title of the theme
set with
[`ggplot2::theme_set()`](https://ggplot2.tidyverse.org/reference/get_theme.html).
A complete theme added with `+` (for example, `+ theme_bw()`) replaces
these settings and the angle of the x-axis text (`text_angle`);
[`ggplot2::theme_set()`](https://ggplot2.tidyverse.org/reference/get_theme.html)
does not.

## Horizontal lines

As long as the reference model's performance is computable, it is always
shown in the plot as a dashed red horizontal line. If
`baseline = "best"`, the baseline model's performance is shown as a
dotted horizontal line. If `!is.na(thres_elpd)` and
`any(stats %in% c("elpd", "mlpd", "gmpd"))`, the value supplied to
`thres_elpd` (which is automatically adapted internally in case of the
MLPD or the GMPD or `deltas = "none"` or `deltas = "uncertainty"`) is
shown as a dot-dashed gray horizontal line for the reference model and,
if `baseline = "best"`, as a long-dashed green horizontal line for the
baseline model.

## Search overfit

With `validate_search = TRUE`, the search is repeated in each LOO CV
fold, so the results include the selection of the predictor terms. With
`show_fulldata_path = TRUE`, the plot also shows (gray triangles) the
results of the submodels along the full-data predictor ranking. For a
submodel size, the gray value minus the main value estimates the search
overfit: how much better the full-data predictor ranking seems because
its search used all observations. The subtitle names the source of the
gray results:

- By default,
  [`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
  stores the fast PSIS-LOO CV along the full-data search path, as with
  `validate_search = FALSE`. It projects only once with all observations
  and uses PSIS-LOO weights on the projected draws. So the gray minus
  main difference also contains a difference of the two methods, which
  the submodel of size 0 (no search) shows. Its size depends on the
  projected draws (`ndraws_pred`, `nclusters_pred`) and on `refit_prj`.

- With `cv_varsel(fulldata_path = TRUE)`, each fold also evaluates the
  submodels along the full-data predictor ranking, in the same way as
  the submodels along the predictor ranking of the fold. For a submodel
  size where the first terms of both rankings are the same set, both
  submodels are the same, so the difference is zero there.

The searches of the folds can use weight perturbation (see
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)),
so they are not exactly the full-data search without one observation.
For `deltas = "all"` and `deltas = "uncertainty"`, both series use the
same baseline model (from the results with validated search if
`baseline = "best"`).

## Examples

``` r
# Data:
dat_gauss <- data.frame(y = df_gaussian$y, df_gaussian$x)

# The `stanreg` fit which will be used as the reference model (with small
# values for `chains` and `iter`, but only for technical reasons in this
# example; this is not recommended in general):
fit <- rstanarm::stan_glm(
  y ~ X1 + X2 + X3 + X4 + X5, family = gaussian(), data = dat_gauss,
  QR = TRUE, chains = 2, iter = 500, refresh = 0, seed = 9876
)

# Run varsel() (here without cross-validation, with L1 search, and with small
# values for `nterms_max` and `nclusters_pred`, but only for the sake of
# speed in this example; this is not recommended in general):
vs <- varsel(fit, method = "L1", nterms_max = 3, nclusters_pred = 10,
             seed = 5555)
print(plot(vs))
```
