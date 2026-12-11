# Extract projected parameter draws and coerce to matrix

This is the [`as.matrix()`](https://rdrr.io/r/base/matrix.html) method
for `projection` objects (returned by
[`project()`](https://mc-stan.org/projpred/dev/reference/project.md),
possibly as elements of a `list`). It extracts the projected parameter
draws and returns them as a matrix. In case of different (i.e.,
nonconstant) weights for the projected draws, see
[`as_draws_matrix.projection()`](https://mc-stan.org/projpred/dev/reference/as_draws_matrix.projection.md)
for a better solution.

## Usage

``` r
# S3 method for class 'projection'
as.matrix(x, nm_scheme = NULL, allow_nonconst_wdraws_prj = FALSE, ...)
```

## Arguments

- x:

  An object of class `projection` (returned by
  [`project()`](https://mc-stan.org/projpred/dev/reference/project.md),
  possibly as elements of a `list`).

- nm_scheme:

  The naming scheme for the columns of the output matrix. Either `NULL`,
  `"rstanarm"`, or `"brms"`, where `NULL` chooses `"rstanarm"` or
  `"brms"` based on the class of the reference model fit (and uses
  `"rstanarm"` if the reference model fit is of an unknown class).

- allow_nonconst_wdraws_prj:

  A single logical value indicating whether to allow projected draws
  with different (i.e., nonconstant) weights (`TRUE`) or not (`FALSE`).
  **CAUTION**: Expert use only because if set to `TRUE`, the weights of
  the projected draws are stored in an attribute `wdraws_prj` and
  handling this attribute requires special care (e.g., when subsetting
  the returned matrix).

- ...:

  Ignored, with a warning.

## Value

An \\S\_{\mathrm{prj}} \times Q\\ matrix of projected draws, with
\\S\_{\mathrm{prj}}\\ denoting the number of projected draws and \\Q\\
the number of parameters. If `allow_nonconst_wdraws_prj` is set to
`TRUE`, the weights of the projected draws are stored in an attribute
`wdraws_prj`. (If `allow_nonconst_wdraws_prj` is `FALSE`, projected
draws with nonconstant weights cause an error.)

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
# value for `ndraws`, but only for the sake of speed in this example; this
# is not recommended in general):
prj <- project(fit, predictor_terms = c("X1", "X3", "X5"), ndraws = 21,
               seed = 9182)

# Applying the as.matrix() generic to the output of project() dispatches to
# the projpred::as.matrix.projection() method:
prj_mat <- as.matrix(prj)

# Since the draws have all the same weight here, we can treat them like
# ordinary MCMC draws, e.g., we can summarize them using the `posterior`
# package:
print(posterior::summarize_draws(
  posterior::as_draws_matrix(prj_mat),
  "median", "mad", function(x) quantile(x, probs = c(0.025, 0.975))
))
#> # A tibble: 5 × 5
#>   variable    median   mad `2.5%` `97.5%`
#>   <chr>        <dbl> <dbl>  <dbl>   <dbl>
#> 1 (Intercept)  0.207 0.202 -0.269   0.594
#> 2 X1           1.70  0.155  1.40    1.97 
#> 3 X3           0.924 0.266  0.560   1.45 
#> 4 X5          -1.21  0.111 -1.53   -0.602
#> 5 sigma        2.01  0.183  1.83    2.35 
# Or visualize them using the `bayesplot` package:
if (requireNamespace("bayesplot", quietly = TRUE)) {
  print(bayesplot::mcmc_intervals(prj_mat))
}
```
