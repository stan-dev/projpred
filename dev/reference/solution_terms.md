# Defunct: predictor terms of a [`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md), [`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md) or [`project()`](https://mc-stan.org/projpred/dev/reference/project.md) run

The `solution_terms()` generic and its methods are defunct and give an
error. Use
[`ranking()`](https://mc-stan.org/projpred/dev/reference/ranking.md)
instead of `solution_terms.vsel()` (output element `fulldata` of
[`ranking()`](https://mc-stan.org/projpred/dev/reference/ranking.md) is
the full-data predictor ranking), and
[`predictor_terms()`](https://mc-stan.org/projpred/dev/reference/predictor_terms.md)
instead of `solution_terms.projection()`.

## Usage

``` r
solution_terms(object, ...)

solution_terms.vsel(object, ...)

solution_terms.projection(object, ...)
```

## Arguments

- object:

  An object of class `vsel` or `projection`.

- ...:

  Ignored.

## Value

None; these functions give an error.
