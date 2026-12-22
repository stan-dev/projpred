# Cross-validation results of a submodel

`submodel_cv()` gives the cross-validation (CV) results of one submodel
from the output of
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
with `validate_search = TRUE`, as an object of the loo package. The elpd
includes the selection of the predictor terms (the search is validated).
It does not include the choice of the submodel size.

## Usage

``` r
submodel_cv(
  object,
  prj = NULL,
  nterms = NULL,
  mcse = NULL,
  draw_ids = NULL,
  ...
)
```

## Arguments

- object:

  An object of class `vsel` (returned by
  [`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md) or
  [`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)).

- prj:

  `NULL` or an object of class `projection` (returned by
  [`project()`](https://mc-stan.org/projpred/dev/reference/project.md))
  for the submodel. It gives the predictor terms of the submodel and the
  in-sample lpd for `p_loo` (or `p_kfold`): the log of the weighted mean
  of the likelihood from
  [`proj_linpred()`](https://mc-stan.org/projpred/dev/reference/pred-projection.md)
  over the projected draws (all, or those of `draw_ids`; for the latent
  projection on the response scale). `prj` must have the observations
  and the projection approach (latent, augmented-data or traditional) of
  `object`. Without `prj`, `p_loo` (or `p_kfold`) is `NA`.

- nterms:

  If `prj` is `NULL`: the submodel size (the submodel has the first
  `nterms` terms of the predictor ranking). If `NULL`,
  [`suggest_size()`](https://mc-stan.org/projpred/dev/reference/suggest_size.md)
  gives it.

- mcse:

  `NULL` or a numeric vector with a Monte Carlo standard error (MCSE) of
  the elpd for each observation, for example from a PSIS-LOO CV of the
  submodel without validated search. Only subsampled LOO CV uses it. If
  `NULL`, the MCSE column is `NA`.

- draw_ids:

  `NULL` or a vector of distinct indices of the projected draws of
  `prj`. The in-sample lpd from `prj` then uses only these draws, with
  their weights (element `wdraws_prj` of `prj`) normalized to sum 1. If
  `NULL`, it uses all projected draws. Only possible with `prj`.

- ...:

  Currently ignored.

## Value

A `list` with the elements:

- `criterion`: `"loo"`, `"loo_subsample"` or `"kfold"`, or `NA` if
  `object` has no usable validated elpd for the submodel.

- `cv`: the object of the loo package (see section Details), or `NULL`.

- `reason`: `NULL`, or a character string that says why `object` has no
  usable validated elpd for the submodel (for example the output of
  [`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md), or
  a submodel whose terms are not the first terms of the predictor
  ranking).

## Details

The result depends on the CV of `object`:

- LOO CV with all observations: criterion `"loo"`, an object of class
  `c("projpred_loo", "loo")`. Its Pareto k values are those of the
  PSIS-LOO weights of the reference model (element `loo_ref` of
  `object`).

- LOO CV with `nloo` below the number of observations: criterion
  `"loo_subsample"`, an object of class
  `c("projpred_loo_ss", "psis_loo_ss", "psis_loo", "importance_sampling_loo", "loo")`.
  The fast PSIS-LOO CV of
  [`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
  along the full-data search path is the approximation of the difference
  estimator. As in the loo package, the estimates have the SE and the
  subsampling SE in two columns;
  [`summary.vsel()`](https://mc-stan.org/projpred/dev/reference/summary.vsel.md)
  gives the square root of the sum of their squares.

- K-fold CV: criterion `"kfold"`, an object of class
  `c("projpred_loo", "kfold", "loo")` with the attributes `K` and
  `folds` (from the attribute `folds` of argument `cvfits` of
  [`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md),
  if it was given).

For the latent projection, the elpd is on the response scale. `p_loo`
(or `p_kfold`) is the in-sample lpd minus the validated elpd.

For a submodel with group-level terms, `submodel_cv()` gives no
validated elpd if the global option `projpred.mlvl_pred_new` is `TRUE`.
The `vsel` object does not store the value of this option, so
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
must run with the same value, and `submodel_cv()` cannot check this.

For LOO CV, the result also has the search overfit: the elpd without
validated search minus the validated elpd, with its SE (attribute
`search_overfit`). The elpd without validated search comes from the LOO
CV along the full-data predictor ranking in the folds of the validated
search (source `"folds"`, argument `fulldata_path` of
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md))
or from the fast PSIS-LOO CV along the full-data search path (source
`"psis"`), whichever is first usable (attribute
`search_overfit_source`). With `"folds"`, both elpd values come from the
same folds, and the search overfit is zero where all folds select the
same terms. With `"psis"`, the search overfit also has the difference
between two projections; its value for `nterms = 0` shows this
difference. If neither source is usable, the result has no search
overfit.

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

# K-fold CV with validated search (with L1 search and small values for `K`
# and `nclusters_pred`, but only for the sake of speed in this example;
# this is not recommended in general):
cvvs <- cv_varsel(fit, cv_method = "kfold", K = 2, method = "L1",
                  nclusters_pred = 20, seed = 5555)
#> Fitting model 1 out of 2
#> Fitting model 2 out of 2
#> Warning: Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#bulk-ess
#> Warning: Tail Effective Samples Size (ESS) is too low, indicating posterior variances and tail quantiles may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#tail-ess
res <- submodel_cv(cvvs, nterms = 2)
print(res$cv)
#> 
#> elpd from projpred (2-fold CV with validated search, submodel size 2).
#> 100 observations.
#> p_kfold is NA (no in-sample lpd).
#> The elpd includes the selection of the predictor terms.
#> 
#>            Estimate   SE
#> elpd_kfold   -223.7  6.1
#> p_kfold          NA   NA
#> kfoldic       447.4 12.1
```
