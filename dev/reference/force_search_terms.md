# Force search terms

A helper function to construct the input for argument `search_terms` of
[`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md) or
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
if certain predictor terms should be forced to be selected first whereas
other predictor terms are optional (i.e., they are subject to the
variable selection, but only after the inclusion of the "forced" terms).

## Usage

``` r
force_search_terms(forced_terms, optional_terms = NULL)
```

## Arguments

- forced_terms:

  A character vector of predictor terms that should be selected first.

- optional_terms:

  A character vector of predictor terms that should be subject to the
  variable selection after the inclusion of the "forced" terms. If
  `NULL` (the default),
  [`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md) and
  [`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
  take the optional terms from their default `search_terms` (all terms
  of the reference model). See section "Details".

## Value

A character vector that may be used as input for argument `search_terms`
of [`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md) or
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md).
If `optional_terms` is `NULL`, the function returns `forced_terms` with
class `forced_search_terms`. Only
[`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md) and
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
make the search terms from this object. Do not combine this object with
other search terms (for example with
[`c()`](https://rdrr.io/r/base/c.html)).

## Details

With `optional_terms = NULL`,
[`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md) and
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
make the search terms from the elements of the default `search_terms`.
They remove the forced terms from each element and drop the elements
that then have no term. They also remove the terms that the forced terms
contain, for example `(1 | g)` if `(x1 | g)` is forced. If the reference
model has no intercept, the forced terms get `0`. A forced term that is
not a term of the reference model gives an error. A forced smooth term
contains the linear terms of its variables (a factor smooth contains
only the linear term of its factor). These linear terms are therefore
not search terms, also if you force them. The forced smooth term then
counts as one term in the submodel size. A forced smooth term with a
`by` factor also forces the `by` factor, as in the default search terms
(the `by` factor counts as a second term). To search the nonlinear part
of a smooth term, force the linear terms of its variables (and its `by`
factor) instead. The smooth term then enters the search after them, as
in the default search.

## See also

[`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md),
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)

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

# We will force X1 and X2 to be selected first:
search_terms_forced <- force_search_terms(
  forced_terms = paste0("X", 1:2),
  optional_terms = paste0("X", 3:5)
)

# Run varsel() (here without cross-validation and with small values for
# `nterms_max`, `nclusters`, and `nclusters_pred`, but only for the sake of
# speed in this example; this is not recommended in general):
vs <- varsel(fit, nclusters = 5, nclusters_pred = 10,
             search_terms = search_terms_forced, seed = 5555)
# Now see, for example, `?print.vsel`, `?plot.vsel`, `?suggest_size.vsel`,
# and `?ranking` for possible post-processing functions.

# The same search terms without a list of the optional terms (varsel()
# takes them from the reference model):
search_terms_forced_dflt <- force_search_terms(paste0("X", 1:2))
```
