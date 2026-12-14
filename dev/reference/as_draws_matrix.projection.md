# Extract projected parameter draws and coerce to `draws_matrix` (see package posterior)

These are the
[`posterior::as_draws()`](https://mc-stan.org/posterior/reference/draws.html)
and
[`posterior::as_draws_matrix()`](https://mc-stan.org/posterior/reference/draws_matrix.html)
methods for `projection` objects (returned by
[`project()`](https://mc-stan.org/projpred/dev/reference/project.md),
possibly as elements of a `list`). They extract the projected parameter
draws and return them as a `draws_matrix`. In case of different (i.e.,
nonconstant) weights for the projected draws, a `draws_matrix` allows
for a safer handling of these weights (safer in contrast to the matrix
returned by
[`as.matrix.projection()`](https://mc-stan.org/projpred/dev/reference/as.matrix.projection.md)),
in particular by providing the natural input for
[`posterior::resample_draws()`](https://mc-stan.org/posterior/reference/resample_draws.html)
(see section "Examples" below).

## Usage

``` r
# S3 method for class 'projection'
as_draws_matrix(x, ...)

# S3 method for class 'projection'
as_draws(x, ...)
```

## Arguments

- x:

  An object of class `projection` (returned by
  [`project()`](https://mc-stan.org/projpred/dev/reference/project.md),
  possibly as elements of a `list`).

- ...:

  Arguments passed to
  [`as.matrix.projection()`](https://mc-stan.org/projpred/dev/reference/as.matrix.projection.md),
  except for `allow_nonconst_wdraws_prj`.

## Value

An \\S\_{\mathrm{prj}} \times Q\\ `draws_matrix` (see
[`posterior::draws_matrix()`](https://mc-stan.org/posterior/reference/draws_matrix.html))
of projected draws, with \\S\_{\mathrm{prj}}\\ denoting the number of
projected draws and \\Q\\ the number of parameters. If the projected
draws have nonconstant weights,
[`posterior::weight_draws()`](https://mc-stan.org/posterior/reference/weight_draws.html)
is applied internally.

## Details

For a multilevel submodel, the group-level variance components follow
the naming scheme and the parametrization of the corresponding package:
With `nm_scheme = "rstanarm"`, the columns `Sigma[<group>:<a>,<a>]` and
`Sigma[<group>:<b>,<a>]` contain the group-level variances and
covariances (per group, the lower triangle of the covariance matrix in
column-major order). With `nm_scheme = "brms"`, the columns
`sd_<group>__<a>` and `cor_<group>__<a>__<b>` contain the group-level
standard deviations and correlations. For the fits of Gaussian submodels
with random intercepts on a fixed basis (see section "Draw-wise
divergence minimizers" of
[projpred-package](https://mc-stan.org/projpred/dev/reference/projpred-package.md)),
the standard deviation of a projected draw is the root mean square of
its group-level effects plus their mean conditional variance.

In case of the augmented-data projection for a multilevel submodel of a
[`brms::categorical()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
reference model, the multilevel parameters (and therefore also their
names) slightly differ from those in the brms reference model fit (see
section "Augmented-data projection" in
[`extend_family()`](https://mc-stan.org/projpred/dev/reference/extend_family.md)'s
documentation).

For a submodel with smooth terms (fitted on the fixed basis of global
option `projpred.smooth_fixed_basis` or with
[`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html)), the columns of
the smooth terms use the basis and the parameter names of the reference
model fit if the fit gives them: a brms fit with `nm_scheme = "brms"`
(columns `bs_<label>_<k>`, `sds_<label>_<k>` and `s_<label>_<k>[<i>]`)
or a
[`rstanarm::stan_gamm4()`](https://mc-stan.org/rstanarm/reference/stan_gamm4.html)
fit with `nm_scheme = "rstanarm"` (columns `<term>.<i>` and
`smooth_sd[<name>]`). The change of basis does not change the
projection. A constant part of a smooth term goes into the intercept.
The SD columns come from the smoothing parameters and the scale of each
`gam()` fit (by default, `gam()` estimates the smoothing parameters with
GCV, or with UBRE for a known scale), as in the mixed-model form of the
smooth term, so they are point estimates for each projected draw. For
the fits on the fixed basis, one smoothing parameter serves all
projected draws, so the SD of a block of coefficients is the root mean
square of the coefficients of the block in each projected draw (in the
basis of the reference model fit, where the coefficients of a block have
the prior N(0, SD^2)); these fits also give the SDs of the null spaces
of
[`rstanarm::stan_gamm4()`](https://mc-stan.org/rstanarm/reference/stan_gamm4.html).
Otherwise, the columns of the smooth terms are the coefficients in the
basis of the submodel fit.

For a submodel with smooth and group-level terms (fitted with
[`gamm4::gamm4()`](https://rdrr.io/pkg/gamm4/man/gamm4.html)), the
columns of the smooth terms are as for a `gam()` submodel, and the
group-level columns are as for a multilevel submodel. The SD columns of
the smooth terms are the SDs of the variance components of the smooth
terms in the lme4 part of the `gamm4()` fit.

For the latent projection, column `sigma` contains the projected latent
dispersion. If `<refmodel>$dis` consists of only `NA`s (see argument
`dis` of
[`init_refmodel()`](https://mc-stan.org/projpred/dev/reference/refmodel-init-get.md)),
there is no column `sigma`.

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

# Projection onto an arbitrary combination of predictor terms (with a small
# value for `nclusters`, but only for illustrative purposes; this is not
# recommended in general):
prj <- project(fit, predictor_terms = c("X1", "X3", "X5"), nclusters = 5,
               seed = 9182)

# Applying the posterior::as_draws_matrix() generic to the output of
# project() dispatches to the projpred::as_draws_matrix.projection()
# method:
prj_draws <- posterior::as_draws_matrix(prj)

# Resample the projected draws according to their weights:
set.seed(3456)
prj_draws_resampled <- posterior::resample_draws(prj_draws, ndraws = 1000)

# The values from the following two objects should be the same (in general,
# this only holds approximately):
print(proportions(table(rownames(prj_draws_resampled))))
#> 
#>     1     2     3     4     5 
#> 0.226 0.214 0.186 0.212 0.162 
print(weights(prj_draws))
#> [1] 0.226 0.214 0.186 0.212 0.162

# Treat the resampled draws like ordinary draws, e.g., summarize them:
print(posterior::summarize_draws(
  prj_draws_resampled,
  "median", "mad", function(x) quantile(x, probs = c(0.025, 0.975))
))
#> # A tibble: 5 × 5
#>   variable    median    mad  `2.5%` `97.5%`
#>   <chr>        <dbl>  <dbl>   <dbl>   <dbl>
#> 1 (Intercept)  0.188 0.0841  0.0742   0.317
#> 2 X1           1.67  0.126   1.49     1.75 
#> 3 X3           0.869 0.218   0.704    1.04 
#> 4 X5          -1.19  0.189  -1.32    -0.990
#> 5 sigma        2.10  0.0185  2.09     2.12 
# Or visualize them using the `bayesplot` package:
if (requireNamespace("bayesplot", quietly = TRUE)) {
  print(bayesplot::mcmc_intervals(prj_draws_resampled))
}
```
