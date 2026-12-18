# Formula of a submodel

For a `projection` object (returned by
[`project()`](https://mc-stan.org/projpred/dev/reference/project.md)),
this method gives the formula of the submodel of the projection. For a
`vsel` object (returned by
[`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md) or
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)),
it gives the formula of the submodel of a given size, without a
projection. The formula has the form that projpred uses for the submodel
fits. Use it, for example, to set up the submodel in another package.
For a `list` of `projection` objects, use
[`lapply()`](https://rdrr.io/r/base/lapply.html).

## Usage

``` r
# S3 method for class 'projection'
formula(x, ...)

# S3 method for class 'vsel'
formula(x, nterms = NULL, ...)
```

## Arguments

- x:

  An object of class `projection` (returned by
  [`project()`](https://mc-stan.org/projpred/dev/reference/project.md))
  or `vsel` (returned by
  [`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md) or
  [`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)).

- ...:

  Ignored, with a warning.

- nterms:

  Only for a `vsel` object: a single non-negative whole number, the
  submodel size (number of predictor terms, not counting the intercept).
  The submodel has the first `nterms` terms of the full-data predictor
  ranking (see
  [`ranking()`](https://mc-stan.org/projpred/dev/reference/ranking.md)),
  as in
  [`project()`](https://mc-stan.org/projpred/dev/reference/project.md)
  with argument `nterms`. If `NULL`, the size that
  [`suggest_size()`](https://mc-stan.org/projpred/dev/reference/suggest_size.md)
  suggests with its default arguments, at most the length of the ranking
  (as in
  [`project()`](https://mc-stan.org/projpred/dev/reference/project.md)).
  For several sizes, use
  `lapply(sizes, function(k) formula(x, nterms = k))`.

## Value

A [`formula`](https://rdrr.io/r/stats/formula.html).

## Details

The right-hand side has an intercept and the predictor terms of the
submodel (for a `projection` object, see
[`predictor_terms()`](https://mc-stan.org/projpred/dev/reference/predictor_terms.md)),
with two changes that projpred applies to its submodel fits:

- The group-level terms of one grouping factor are merged into one term.
  For example, `(1 | g) + (x1 | g)` becomes `(x1 | g)`, and
  `(1 || g) + (0 + x1 || g)` (uncorrelated group-level effects) becomes
  `(x1 || g)`.

- A linear main-effect term is dropped if the submodel also has a smooth
  term of the same variable. For example, `x1 + s(x1)` becomes `s(x1)`,
  and `x1 + f + s(x1, by = f)` becomes `f + s(x1, by = f)`. A factor
  smooth covers only its factor: `x1 + f + s(x1, f, bs = "fs")` becomes
  `x1 + s(x1, f, bs = "fs")`.

The term labels of the formula can differ from
[`predictor_terms()`](https://mc-stan.org/projpred/dev/reference/predictor_terms.md)
in the order of the variables of an interaction (for example, `x2:x1`
instead of `x1:x2`).

The left-hand side is the response of the formula of the reference model
object (element `formula` of the output of
[`get_refmodel()`](https://mc-stan.org/projpred/dev/reference/refmodel-init-get.md)).
It has only the response variable, so it can differ from the left-hand
side of the reference model fit:

- For a two-column binomial response (`cbind(successes, failures)`), the
  left-hand side is only the first column. The projection still uses the
  numbers of trials (`successes + failures`): projpred keeps them in the
  reference model object (element `wobs`), not in the formula. The
  latent projection takes them from element `latent_oscale_vars` of the
  family (see
  [`extend_family()`](https://mc-stan.org/projpred/dev/reference/extend_family.md)).

- For a brms reference model, the left-hand side is only the response
  variable, without addition terms such as `trials()` or
  [`weights()`](https://rdrr.io/r/stats/weights.html). The projection
  still uses them: projpred keeps the numbers of trials (or the weights)
  in the reference model object (element `wobs`), not in the formula.

- For the latent projection, the left-hand side is the latent response.

Observation weights and offsets are not part of the formula. projpred
fits the submodels with the offsets of the reference model (as an
argument of the submodel fitter) and adds the offsets to the
predictions. If you fit the submodel in another package, add the offsets
there.

The environment of the formula is that of the reference model formula,
with one exception. For `mo()` terms, projpred gives the reference model
formula an additional environment that holds only projpred's `mo()`. Its
parent is the original environment (the global environment if the
formula had none). The formula gets the original environment, so `mo` in
the formula is the `mo()` that this environment finds (for example,
[`brms::mo()`](https://paulbuerkner.com/brms/reference/mo.html)), or
none. Thus brms can use the formula, but
[`stats::model.frame()`](https://rdrr.io/r/stats/model.frame.html)
cannot evaluate its `mo()` terms.

For a `vsel` object, the formula is that of
`project(x, nterms = nterms)`, for both values of argument `refit_prj`
of [`project()`](https://mc-stan.org/projpred/dev/reference/project.md).

For a `projection` object: with `refit_prj = FALSE` in
[`project()`](https://mc-stan.org/projpred/dev/reference/project.md),
the submodel fits come from the search. After an L1 search, these fits
are the L1-penalized fits of the search path. A fit of this formula in
another package gives other coefficients.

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
# value for `nclusters`, but only for the sake of speed in this example;
# this is not recommended in general):
prj <- project(fit, predictor_terms = c("X1", "X3", "X5"), nclusters = 10,
               seed = 9182)
print(formula(prj)) # gives `y ~ X1 + X3 + X5`
#> y ~ X1 + X3 + X5
#> <environment: 0x55b78e594e30>
```
