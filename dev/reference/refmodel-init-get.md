# Reference model and more general information

Function `get_refmodel()` is a generic function whose methods usually
call `init_refmodel()` which is the underlying workhorse (and may also
be used directly without a call to `get_refmodel()`).

Both, `get_refmodel()` and `init_refmodel()`, create an object
containing information needed for the projection predictive variable
selection, namely about the reference model, the submodels, and how the
projection should be carried out. For the sake of simplicity, the
documentation may refer to the resulting object also as "reference
model" or "reference model object", even though it also contains
information about the submodels and the projection.

A "typical" reference model object is created by
`get_refmodel.stanreg()` and
[`brms::get_refmodel.brmsfit()`](https://paulbuerkner.com/brms/reference/get_refmodel.brmsfit.html),
either implicitly by a call to a top-level function such as
[`project()`](https://mc-stan.org/projpred/dev/reference/project.md),
[`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md), and
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
or explicitly by a call to `get_refmodel()`. All non-"typical" reference
model objects will be called "custom" reference model objects.

Some arguments are for \\K\\-fold cross-validation (\\K\\-fold CV) only;
see
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
for the use of \\K\\-fold CV in projpred.

## Usage

``` r
get_refmodel(object, ...)

# S3 method for class 'refmodel'
get_refmodel(object, ...)

# S3 method for class 'vsel'
get_refmodel(object, ...)

# S3 method for class 'projection'
get_refmodel(object, ...)

# Default S3 method
get_refmodel(object, family = NULL, ...)

# S3 method for class 'stanreg'
get_refmodel(
  object,
  latent = FALSE,
  dis = NULL,
  cvfun = NULL,
  cvrefbuilder = NULL,
  ...
)

init_refmodel(
  object,
  data,
  formula,
  family,
  ref_predfun = NULL,
  div_minimizer = NULL,
  proj_predfun = NULL,
  extract_model_data = NULL,
  cvfun = NULL,
  cvfits = NULL,
  dis = NULL,
  cvrefbuilder = NULL,
  called_from_cvrefbuilder = FALSE,
  ...
)
```

## Arguments

- object:

  For `init_refmodel()`, an object that the functions from arguments
  `extract_model_data` and `ref_predfun` can be applied to, with a
  `NULL` object being treated specially (see section "Value" below). For
  `get_refmodel.default()`, an object that function
  [`family()`](https://rdrr.io/r/stats/family.html) can be applied to in
  order to retrieve the family (if argument `family` is `NULL`),
  additionally to the properties required for `init_refmodel()`. For
  non-default methods of `get_refmodel()`, an object of the
  corresponding class.

- ...:

  For `get_refmodel.default()` and `get_refmodel.stanreg()`: arguments
  passed to `init_refmodel()`. For the `get_refmodel()` generic:
  arguments passed to the appropriate method. For `init_refmodel()`:
  arguments passed to
  [`extend_family()`](https://mc-stan.org/projpred/dev/reference/extend_family.md)
  (apart from `family`).

- family:

  An object of class `family` representing the observation model (i.e.,
  the distributional family for the response) of the *submodels*.
  (However, the link and the inverse-link function of this `family` are
  also used for quantities like predictions and fitted values related to
  the *reference model*.) May be `NULL` for `get_refmodel.default()` in
  which case the family is retrieved from `object`. For custom reference
  models, `family` does not have to coincide with the family of the
  reference model (if the reference model possesses a formal `family` at
  all). In typical reference models, however, these families do
  coincide. Furthermore, the latent projection is an exception where
  `family` is not the family of the submodels (in that case, the family
  of the submodels is the
  [`gaussian()`](https://rdrr.io/r/stats/family.html) family).

- latent:

  A single logical value indicating whether to use the latent projection
  (`TRUE`) or not (`FALSE`). Note that setting `latent = TRUE` causes
  all arguments starting with `augdat_` to be ignored. The latent
  projection does not support the
  [`brms::categorical()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
  family; use the augmented-data projection for it.

- dis:

  A vector of posterior draws for the reference model's dispersion
  parameter or—more precisely—the posterior values for the reference
  model's parameter-conditional predictive variance (assuming that this
  variance is the same for all observations). May be `NULL` if the
  submodels have no dispersion parameter or if the submodels do have a
  dispersion parameter, but `object` is `NULL` (in which case `0` is
  used for `dis`). Note that for the
  [`gaussian()`](https://rdrr.io/r/stats/family.html) `family`, `dis` is
  the standard deviation, not the variance. For the negative binomial
  family, `dis` holds the draws of the shape parameter.

- cvfun:

  For \\K\\-fold CV only. A function that, given a fold indices vector,
  fits the reference model separately for each fold and returns the
  \\K\\ model fits as a `list`. If `object` is `NULL`, `cvfun` may be
  `NULL` for using an internal default. Only one of `cvfits` and `cvfun`
  needs to be provided (for \\K\\-fold CV). Note that `cvfits` takes
  precedence over `cvfun`, i.e., if both are provided, `cvfits` is used.
  For `get_refmodel.stanreg()`, `cvfun = NULL` uses an internal default
  based on
  [`rstanarm::kfold.stanreg()`](https://mc-stan.org/rstanarm/reference/kfold.stanreg.html).

- cvrefbuilder:

  For \\K\\-fold CV only. A function that, given a reference model fit
  for fold \\k \in \\1, ..., K\\\\, returns an object of the same type
  as `init_refmodel()` does. The reference model fit for fold \\k\\ is
  the \\k\\-th element of the return value of `cvfun` or the \\k\\-th
  element of the `list` supplied to `cvfits` (either here in
  `init_refmodel()` or in
  [`cv_varsel.refmodel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)),
  extended by elements `omitted` (containing the indices of the left-out
  observations in that fold) and `projpred_k` (containing the integer
  \\k\\) if that \\k\\-th element is a `list` itself (otherwise,
  `omitted` and `projpred_k` are appended as attributes). Argument
  `cvrefbuilder` may be `NULL` for using an internal default:
  `get_refmodel()` if `object` is not `NULL` and a function calling
  `init_refmodel()` appropriately (with the assumption `dis = 0`) if
  `object` is `NULL`. For `get_refmodel.stanreg()`,
  `cvrefbuilder = NULL` uses an internal default that calls
  `get_refmodel()` on the fold-wise fit with the arguments `latent`,
  `dis`, and `...` of the original call and with
  `called_from_cvrefbuilder = TRUE`. Method
  [`brms::get_refmodel.brmsfit()`](https://paulbuerkner.com/brms/reference/get_refmodel.brmsfit.html)
  (brms 2.24.0 or later) has this argument, too. Its default also passes
  `resp` and a fold-wise `brms_seed` (see
  [`extend_family()`](https://mc-stan.org/projpred/dev/reference/extend_family.md)).
  A custom `cvrefbuilder` is needed, for example, if the reference model
  uses custom functions that depend on the posterior draws (see
  [`extend_family()`](https://mc-stan.org/projpred/dev/reference/extend_family.md)).

- data:

  A `data.frame` containing the data to use for the projection
  predictive variable selection. The `contrasts` attributes of the
  factor columns (see
  [`contrasts()`](https://rdrr.io/r/stats/contrasts.html)) set the
  contrasts of these predictors in the submodels; for other factors, the
  submodels use `options("contrasts")`. The `stanreg` method of
  `get_refmodel()` takes the contrasts from the rstanarm fit (except for
  [`rstanarm::stan_gamm4()`](https://mc-stan.org/rstanarm/reference/stan_gamm4.html),
  which does not store them), and brms sets these attributes. For custom
  reference models, the columns of `data` do not necessarily have to
  coincide with those of the dataset used for fitting the reference
  model, but keep in mind that a row-subset of `data` is used for
  argument `newdata` of `ref_predfun` during \\K\\-fold CV.

- formula:

  The full formula to use for the search procedure. For custom reference
  models, this does not necessarily coincide with the reference model's
  formula. For general information about formulas in R, see
  [`formula`](https://rdrr.io/r/stats/formula.html). For information
  about possible right-hand side (i.e., predictor) terms in `formula`
  here, see the main vignette and section "Formula terms" below. For
  multilevel formulas, see also package lme4 (in particular, functions
  [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) and
  [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html)). For
  additive formulas, see also packages mgcv (in particular, function
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html)) and gamm4 (in
  particular, function
  [`gamm4::gamm4()`](https://rdrr.io/pkg/gamm4/man/gamm4.html)).

- ref_predfun:

  Prediction function for the linear predictor of the reference model,
  including offsets (if existing). See also section "Arguments
  `ref_predfun`, `proj_predfun`, and `div_minimizer`" below. If `object`
  is `NULL`, `ref_predfun` is ignored and an internal default is used
  instead.

- div_minimizer:

  A function for minimizing the Kullback-Leibler (KL) divergence from
  the reference model to a submodel (i.e., for performing the projection
  of the reference model onto a submodel). The output of `div_minimizer`
  is used, e.g., by `proj_predfun`'s argument `fits`. See also section
  "Arguments `ref_predfun`, `proj_predfun`, and `div_minimizer`" below.

- proj_predfun:

  Prediction function for the linear predictor of a submodel onto which
  the reference model is projected. See also section "Arguments
  `ref_predfun`, `proj_predfun`, and `div_minimizer`" below.

- extract_model_data:

  A function for fetching some variables (response, observation weights,
  offsets) from the original dataset (supplied to argument `data`) or
  from a new dataset. May be `NULL` for using an internal default that
  essentially corresponds to
  [`y_wobs_offs()`](https://mc-stan.org/projpred/dev/reference/y_wobs_offs.md).
  For a 2-column binomial response (successes and failures), this
  internal default uses the sums of the two columns (the numbers of
  trials) as observation weights. Then a `newdata` in prediction
  functions must contain the variables of the response columns, or the
  call must supply `weightsnew`. The latent projection uses observation
  weights of 1 instead and gets the numbers of trials from the response
  columns (see argument `latent_oscale_vars` of
  [`extend_family()`](https://mc-stan.org/projpred/dev/reference/extend_family.md));
  a `newdata` on response scale then needs the variables of the response
  columns. See also section "Argument `extract_model_data`" below.

- cvfits:

  For \\K\\-fold CV only. A `list` containing the \\K\\ reference model
  refits from which reference model objects are created. This `list`
  needs to have an attribute called `folds`, consisting of an integer
  vector giving the fold indices (one fold index per observation). Only
  one of `cvfits` and `cvfun` needs to be provided (for \\K\\-fold CV).
  Note that `cvfits` takes precedence over `cvfun`, i.e., if both are
  provided, `cvfits` is used.

- called_from_cvrefbuilder:

  A single logical value indicating whether `init_refmodel()` is called
  from a `cvrefbuilder` function (`TRUE`) or not (`FALSE`). Currently,
  `TRUE` only causes some warnings to be suppressed (warnings which
  don't need to be thrown for each of the \\K\\ reference model objects
  because it is sufficient to throw them for the original reference
  model object only). This argument is mainly for internal use, but may
  also be helpful for users with a custom `cvrefbuilder` function.

## Value

An object that can be passed to all the functions that take the
reference model fit as the first argument, such as
[`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md),
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md),
[`project()`](https://mc-stan.org/projpred/dev/reference/project.md),
[`proj_linpred()`](https://mc-stan.org/projpred/dev/reference/pred-projection.md),
and
[`proj_predict()`](https://mc-stan.org/projpred/dev/reference/pred-projection.md).
Usually, the returned object is of class `refmodel`. However, if
`object` is `NULL`, the returned object is of class `datafit` as well as
of class `refmodel` (with `datafit` being first). Objects of class
`datafit` are handled differently at several places throughout this
package.

The elements of the returned object are not meant to be accessed
directly but instead via downstream functions (see the functions
mentioned above as well as
[`predict.refmodel()`](https://mc-stan.org/projpred/dev/reference/predict.refmodel.md)).

## Formula terms

Although bad practice (in general), a reference model lacking an
intercept can be used within projpred. However, it will always be
projected onto submodels which *include* an intercept. The reason is
that even if the true intercept in the reference model is zero, this
does not need to hold for the submodels.

In multilevel (group-level) terms, function calls on the right-hand side
of the `|` character (e.g., `(1 | gr(group_variable))`, which is
possible in brms) are currently not allowed in projpred.

Group terms with a brms correlation ID, such as `(1 + x |p| g)`, are
used without the ID (here `(1 + x | g)`), and a message tells about
this. Group terms with `||` (uncorrelated group-level effects), such as
`(1 + x || g)`, give submodels with uncorrelated group-level effects for
the terms of the left-hand side, and the search can select a group-level
slope without the group-level intercept. Several group terms of one
grouping factor, each with `||` or with one term on the left-hand side,
such as `(1 | g) + (0 + x | g)` or `(1 || g) + (0 + x || g)`, are used
as one `||` term (here `(1 + x || g)`). For a brms reference model, a
`|` term counts here only if it has one coefficient, so
`(1 | g) + (0 + f | g)` with a factor `f` is not used as a `||` term. In
the submodels, the coefficients of one term of the left-hand side (for
example of a factor) stay correlated, as in lme4. brms models all
coefficients of a `||` term as uncorrelated. For a brms reference model,
a factor with treatment contrasts in a `||` term therefore gets one
uncorrelated group-level effect per coefficient in the submodels. As in
brms, the coefficients follow the `||` term as written: without the
group-level intercept, a factor has one coefficient per level. Several
`||` terms of one grouping factor stay apart if a merge would change
these coefficients, for example `(1 || g) + (0 + f || g)`. Predictions
for new data stop if the new data have a value of such a factor that the
data of the reference model do not have. `init_refmodel()` stops for
another term with more than one coefficient (for example an ordered
factor, `factor(x)` or an interaction with a factor). `init_refmodel()`
also stops for `||` with the
[`brms::categorical()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
family. Other group terms of one grouping factor, such as
`(x | g) + (0 + z | g)`, are merged into one term with correlations in
the submodels (here `(x + z | g)`), and `init_refmodel()` gives a
warning (no warning if all these terms have the same brms correlation
ID).

For additive models, only
[`mgcv::s()`](https://rdrr.io/pkg/mgcv/man/s.html) and
[`mgcv::t2()`](https://rdrr.io/pkg/mgcv/man/t2.html) are currently
supported as smooth terms, written without a namespace (`s(x)`, not
`mgcv::s(x)`). Apart from the predictors, these can have only the
arguments `k` (the basis dimension) and `bs` (the basis type; one of
`"tp"`, `"cr"`, and `"ps"`). The value of `k` needs to be a whole number
and the value of `bs` a string (not a variable or another expression).
In [`mgcv::t2()`](https://rdrr.io/pkg/mgcv/man/t2.html), they can also
be given with [`c()`](https://rdrr.io/r/base/c.html), with one value per
predictor. In [`mgcv::s()`](https://rdrr.io/pkg/mgcv/man/s.html), the
bases `"cr"` and `"ps"` need a single predictor. For example, for
smoothing the effect of a predictor `x`, `s(x)`, `s(x, k = 5)`,
`s(x, bs = "cr")`, and `t2(x)` are allowed. For smoothing the joint
effect of two predictors `x` and `z`, `s(x, z)`, `t2(x, z)`, and
`t2(x, z, k = c(4, 6))` are allowed (and analogously for higher-order
joint effects, e.g., of three predictors). A value of `k` below the
smallest basis dimension that mgcv uses for the basis gives an error,
and so do two smooth terms of the same predictors that differ only in
`k` or `bs`. A smooth term can also have the argument `by` with the name
of an unordered factor with at least two levels, for example
`s(x, by = id)` (one smooth for each level of `id`). The search adds
such a term together with the main effect of the factor (here
`id + s(x, by = id)`), and the main effect is also a search term of its
own. A smooth term with `by` and a smooth term of the same predictors
without `by` (for example `s(x)` and `s(x, by = id)`) are not allowed in
one formula. A character `by` variable becomes a factor. Numeric and
ordered-factor `by` variables are not supported. A `by` variable must
not be a grouping factor of a group-level term (for example
`s(x, by = g) + (1 | g)`), also not in argument `search_terms` of
[`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md) and
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md),
because a level that the fit does not know has no prediction; use a
factor smooth `s(x, g, bs = "fs")` instead. In
[`mgcv::s()`](https://rdrr.io/pkg/mgcv/man/s.html), `bs = "fs"` gives a
factor smooth (a smooth with penalized effects for each level of a
factor, as a group-level term), for example `s(x, id, bs = "fs")`. The
factor must be the last predictor and an unordered factor (a character
variable becomes a factor), and argument `by` is not allowed with it.
The search adds a factor smooth after the linear terms of its other
predictors, without the main effect of the factor. For a level of the
factor that the submodel fit does not know (for example in new data or
in a LOO CV fold), the factor smooth contributes 0 (the prediction for
an average level). The factor must not be a `by` variable or a variable
of a population-level term other than its main effect. A group-level
term of the same factor (for example `(1 | id)`) overlaps the penalized
level effects of the factor smooth. With `s(x, g, bs = "fs") + (1 | g)`,
the factor smooth takes the intercepts of the levels, so the projected
SD of `(1 | g)` can be 0, and new levels of `g` then get no variation
between the groups. Note that all smooth terms need to be included in
`formula` (there is no `random` argument as in
[`rstanarm::stan_gamm4()`](https://mc-stan.org/rstanarm/reference/stan_gamm4.html),
for example).

## Monotonic terms

Monotonic terms `mo(x)` (see
[`brms::mo()`](https://paulbuerkner.com/brms/reference/mo.html)) are
supported for an ordered factor `x` or an integer `x`. In the submodels,
projpred codes `mo(x)` by the indicators of \\x \geq l_k\\ for the
levels \\l_1, \ldots, l_D\\ of `x` above the lowest level \\l_0\\. As in
brms, the levels of an integer `x` are all integers from \\\min(x)\\ to
\\\max(x)\\ in the training data, also those that do not occur in the
data (the indicators of such values are equal to those of the next
value). Argument `id` of
[`brms::mo()`](https://paulbuerkner.com/brms/reference/mo.html) has no
effect in projpred. New data must not have values of `x` outside the
levels of the training data (in \\K\\-fold CV, the training data of a
fold). An ordered factor `x` must be a factor or a character vector in
new data, and an integer `x` must be an integer. Monotonic terms are not
supported in group-level terms. A group-level slope of `x` (for example
`(x | g)`) is supported: in the default search terms, its
population-level part is `mo(x)`. The intercept and the indicators of
`mo(x)` span the linear term `x`, so `mo(x)` enters the forward search
only after `x` if `x` is a search term (as a smooth term `s(x)` does),
and [`project()`](https://mc-stan.org/projpred/dev/reference/project.md)
drops `x` from a submodel with an intercept and `mo(x)` (with a
message).

If no observation has a value inside the range of an integer `x`, the
indicator of this value equals the indicator of the next value. In LOO
CV with validated search, this also occurs if only the left-out
observation has the value. The GLM submodel fitter and the fits of
additive submodels on a fixed basis handle equal indicators.
[`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) and
[`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) drop one of
them with a warning, the fits of
[`gamm4::gamm4()`](https://rdrr.io/pkg/gamm4/man/gamm4.html) (submodels
with group-level and smooth terms) stop with an error, and the
predictions of [`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html)
fail. To avoid this, use an ordered factor without unused levels.

In a monotonic projection (see global option `projpred.mo_monotone`
below), the projected effect of each `mo()` term is monotonic: the
coefficients of its indicators have the same sign. If the unconstrained
projection of a projected draw (or cluster) is monotonic, projpred keeps
it. Otherwise, projpred takes the sign from the unconstrained projection
of the same draw onto the full model (all predictor terms of `formula`):
the sign of the sum of the coefficients of the same term (same name and
same coding of its factors). In `mo(x) * z`, for example, the full-model
term `mo(x)` is the effect of `x` at `z = 0`. If the full model does not
have the term (possible with custom `search_terms`) or if the projection
onto the full model fails, projpred takes the sign of the sum of the
unconstrained coefficients in the submodel. In an interaction of a
`mo()` term with a factor (for example `mo(x):f`), each column of the
factor has its own monotonic effect, as in brms. So in `mo(x) * f`, the
effect of `x` within a level of `f` other than the first is the sum of
two monotonic effects, and this sum is not necessarily monotonic.
[`mo_effects()`](https://mc-stan.org/projpred/dev/reference/mo_effects.md)
gives the projected effects in the parametrization of brms.

Monotonic projections are supported for forward search. They are
supported for submodels without group-level and smooth terms (with the
default submodel fitter), for multilevel submodels with the
[`gaussian()`](https://rdrr.io/r/stats/family.html) family (also in the
latent projection), and for additive submodels with a fit on a fixed
basis (the [`gaussian()`](https://rdrr.io/r/stats/family.html) family
with the identity link, also in the latent projection, without
group-level terms or with random intercepts only; see section "Draw-wise
divergence minimizers" in
[`?projpred`](https://mc-stan.org/projpred/dev/reference/projpred-package.md)).
The constrained fit of an additive submodel keeps the smoothing
parameters of the unconstrained fit. They are not supported for L1
search, the augmented-data projection, custom divergence minimizers,
multilevel submodels without smooth terms with another family, terms
with more than one `mo()` call, and `mo()` calls inside other calls. An
additive submodel without a constrained fit on a fixed basis (for
example with a [`mgcv::t2()`](https://rdrr.io/pkg/mgcv/man/t2.html) term
and group-level terms, with group-level slopes, or with another family)
gets the unconstrained projection. With group-level terms and another
family than [`gaussian()`](https://rdrr.io/r/stats/family.html) (not in
the latent projection),
[`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md) and
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
stop, because the search can reach a multilevel submodel without smooth
terms;
[`project()`](https://mc-stan.org/projpred/dev/reference/project.md)
stops only if it projects such a submodel.

Global option `projpred.mo_monotone` has three values:

- `NA` (the default, also if the option is not set): monotonic
  projections. For an additive submodel without a constrained fit on a
  fixed basis, the coefficients of the indicators are not constrained,
  and projpred gives one message per call of
  [`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md),
  [`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
  or
  [`project()`](https://mc-stan.org/projpred/dev/reference/project.md)
  that names these submodels. For the other unsupported cases, projpred
  throws an error before the search or the projection starts.

- `TRUE`: monotonic projections. projpred throws an error for all cases
  that are not supported, also for an additive submodel without a
  constrained fit on a fixed basis (this error comes when the submodel
  is projected).

- `FALSE`: the coefficients of the indicators are not constrained (so
  the projected effect of `x` is not necessarily monotonic), and all
  these cases are supported. projpred gives no message.

projpred reads the option when it projects. With `refit_prj = FALSE`,
the submodel fits of the search are reused, so the value of the option
at the time of the search applies. In a parallel run, the workers use
the value of the option in the main R session. In a screened forward
search (argument `search_screen` of
[`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md) and
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)),
the screening criterion ranks the candidates without the monotonicity
constraint; the exact projections onto the m best candidates apply it.

## Arguments `ref_predfun`, `proj_predfun`, and `div_minimizer`

Arguments `ref_predfun`, `proj_predfun`, and `div_minimizer` may be
`NULL` for using an internal default (see
[projpred-package](https://mc-stan.org/projpred/dev/reference/projpred-package.md)
for the functions used by the default divergence minimizers). Otherwise,
let \\N\\ denote the number of observations (in case of CV, these may be
reduced to each fold), \\S\_{\mathrm{ref}}\\ the number of posterior
draws for the reference model's parameters, and \\S\_{\mathrm{prj}}\\
the number of draws for the parameters of a submodel that the reference
model has been projected onto (short: the number of projected draws).
For the augmented-data projection, let \\C\_{\mathrm{cat}}\\ denote the
number of response categories, \\C\_{\mathrm{lat}}\\ the number of
latent response categories (which typically equals \\C\_{\mathrm{cat}} -
1\\), and define \\N\_{\mathrm{augcat}} := N \cdot C\_{\mathrm{cat}}\\
as well as \\N\_{\mathrm{auglat}} := N \cdot C\_{\mathrm{lat}}\\. Then
the functions supplied to these arguments need to have the following
prototypes:

- `ref_predfun`: `ref_predfun(fit, newdata = NULL)` where:

  - `fit` accepts the reference model fit as given in argument `object`
    (but possibly refitted to a subset of the observations, as done in
    \\K\\-fold CV).

  - `newdata` accepts either `NULL` (for using the original dataset,
    typically stored in `fit`) or data for new observations (at least in
    the form of a `data.frame`).

- `proj_predfun`: `proj_predfun(fits, newdata)` where:

  - `fits` accepts a `list` of length \\S\_{\mathrm{prj}}\\ containing
    this number of submodel fits. This `list` is the same as that
    returned by
    [`project()`](https://mc-stan.org/projpred/dev/reference/project.md)
    in its output element `outdmin` (which in turn is the same as the
    return value of `div_minimizer`, except if
    [`project()`](https://mc-stan.org/projpred/dev/reference/project.md)
    was used with an `object` of class `vsel` based on an L1 search as
    well as with `refit_prj = FALSE`).

  - `newdata` accepts data for new observations (at least in the form of
    a `data.frame`).

- `div_minimizer` does not need to have a specific prototype, but it
  needs to be able to be called with the following arguments:

  - `formula` accepts either a standard
    [`formula`](https://rdrr.io/r/stats/formula.html) with a single
    response (if \\S\_{\mathrm{prj}} = 1\\ or in case of the
    augmented-data projection) or a
    [`formula`](https://rdrr.io/r/stats/formula.html) with
    \\S\_{\mathrm{prj}} \> 1\\ response variables
    [`cbind()`](https://rdrr.io/r/base/cbind.html)-ed on the left-hand
    side in which case the projection has to be performed for each of
    the response variables separately.

  - `data` accepts a `data.frame` to be used for the projection. In case
    of the traditional or the latent projection, this dataset has \\N\\
    rows. In case of the augmented-data projection, this dataset has
    \\N\_{\mathrm{augcat}}\\ rows.

  - `family` accepts an object of class `family`.

  - `weights` accepts either observation weights (at least in the form
    of a numeric vector) or `NULL` (for using a vector of ones as
    weights). In LOO CV with `validate_search = TRUE`, the left-out
    observation gets weight 0. `div_minimizer` must then give the fit
    without this observation. The default `div_minimizer` gives this fit
    without the response of this observation. For Gaussian additive
    submodels without group-level terms, its fixed basis of the smooth
    terms uses the predictor values of this observation (see option
    `projpred.smooth_fixed_basis` in
    [internal-global-options](https://mc-stan.org/projpred/dev/reference/internal-global-options.md)).

  - `projpred_var` accepts an \\N \times S\_{\mathrm{prj}}\\ matrix of
    predictive variances (necessary for projpred's internal GLM fitter)
    in case of the traditional or the latent projection and an
    \\N\_{\mathrm{augcat}} \times S\_{\mathrm{prj}}\\ matrix (containing
    only `NA`s) in case of the augmented-data projection.

  - `projpred_ws_aug` accepts an \\N \times S\_{\mathrm{prj}}\\ matrix
    of expected values for the response in case of the traditional or
    the latent projection and an \\N\_{\mathrm{augcat}} \times
    S\_{\mathrm{prj}}\\ matrix of probabilities for the response
    categories in case of the augmented-data projection.

  - `...` accepts further arguments specified by the user (or by
    projpred).

The return value of these functions needs to be:

- `ref_predfun`: for the traditional or the latent projection, an \\N
  \times S\_{\mathrm{ref}}\\ matrix; for the augmented-data projection,
  an \\S\_{\mathrm{ref}} \times N \times C\_{\mathrm{lat}}\\ array (the
  only exception is the augmented-data projection for the
  [`binomial()`](https://rdrr.io/r/stats/family.html) family in which
  case `ref_predfun` needs to return an \\N \times S\_{\mathrm{ref}}\\
  matrix just like for the traditional projection because the array is
  constructed by an internal wrapper function).

- `proj_predfun`: for the traditional or the latent projection, an \\N
  \times S\_{\mathrm{prj}}\\ matrix; for the augmented-data projection,
  an \\N \times C\_{\mathrm{lat}} \times S\_{\mathrm{prj}}\\ array.

- `div_minimizer`: a `list` of length \\S\_{\mathrm{prj}}\\ containing
  this number of submodel fits.

## Argument `extract_model_data`

The function supplied to argument `extract_model_data` needs to have the
prototype

    extract_model_data(object, newdata, wrhs = NULL, orhs = NULL,
                       extract_y = TRUE)

where:

- `object` accepts the reference model fit as given in argument `object`
  (but possibly refitted to a subset of the observations, as done in
  \\K\\-fold CV).

- `newdata` accepts data for new observations (at least in the form of a
  `data.frame`).

- `wrhs` accepts at least (i) a right-hand side formula consisting only
  of the variable in `newdata` containing the observation weights
  or (ii) `NULL` for using the observation weights corresponding to
  `newdata` (typically, the observation weights are stored in a column
  of `newdata`; if the model was fitted without observation weights, a
  vector of ones should be used).

- `orhs` accepts at least (i) a right-hand side formula consisting only
  of the variable in `newdata` containing the offsets or (ii) `NULL` for
  using the offsets corresponding to `newdata` (typically, the offsets
  are stored in a column of `newdata`; if the model was fitted without
  offsets, a vector of zeros should be used).

- `extract_y` accepts a single logical value indicating whether output
  element `y` (see below) shall be `NULL` (`FALSE`) or not (`TRUE`).

The return value of `extract_model_data` needs to be a `list` with
elements `y`, `weights`, and `offset`, each being a numeric vector
containing the data for the response, the observation weights, and the
offsets, respectively. An exception is that `y` may also be `NULL`
(depending on argument `extract_y`), a non-numeric vector, or a
`factor`.

The weights and offsets returned by `extract_model_data` will be assumed
to hold for the reference model as well as for the submodels.

`init_refmodel()` calls `extract_model_data` once for the training data
(argument `object`, `newdata = NULL` replaced by argument `data`,
`wrhs = NULL`, `orhs = NULL`, and `extract_y = TRUE`). Later calls with
these arguments (for example by the prediction functions without
`newdata`, `weightsnew`, and `offsetnew`) get this result and do not
call the function again (with `extract_y = FALSE`, output element `y` is
then `NULL`). So the result needs to depend only on the arguments.

Above, arguments `wrhs` and `orhs` were assumed to have defaults of
`NULL`. It should be possible to use defaults other than `NULL`, but we
strongly recommend to use `NULL`. If defaults other than `NULL` are
used, they need to imply the behaviors described at items "(ii)" (see
the descriptions of `wrhs` and `orhs`).

## Augmented-data projection

If a custom reference model for an augmented-data projection is needed,
see also
[`extend_family()`](https://mc-stan.org/projpred/dev/reference/extend_family.md).

For the augmented-data projection, the response vector resulting from
`extract_model_data` is internally coerced to a `factor` (using
[`as.factor()`](https://rdrr.io/r/base/factor.html)). The levels of this
`factor` have to be identical to `family$cats` (*after* applying
[`extend_family()`](https://mc-stan.org/projpred/dev/reference/extend_family.md)
internally; see
[`extend_family()`](https://mc-stan.org/projpred/dev/reference/extend_family.md)'s
argument `augdat_y_unqs`).

Note that response-specific offsets (i.e., one length-\\N\\ offset
vector per response category) are not supported by projpred yet. So far,
only offsets which are the same across all response categories are
supported. This is why in case of the
[`brms::categorical()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
family, offsets are currently not supported at all.

Currently, `object = NULL` (i.e., a `datafit`; see section "Value") is
not supported in case of the augmented-data projection.

## Latent projection

If a custom reference model for a latent projection is needed, see also
[`extend_family()`](https://mc-stan.org/projpred/dev/reference/extend_family.md).

For the latent projection, `family$cats` (*after* applying
[`extend_family()`](https://mc-stan.org/projpred/dev/reference/extend_family.md)
internally; see
[`extend_family()`](https://mc-stan.org/projpred/dev/reference/extend_family.md)'s
argument `latent_y_unqs`) currently must not be `NULL` if the original
(i.e., non-latent) response is a `factor`. Conversely, if `family$cats`
(*after* applying
[`extend_family()`](https://mc-stan.org/projpred/dev/reference/extend_family.md))
is non-`NULL`, the response vector resulting from `extract_model_data`
is internally coerced to a `factor` (using
[`as.factor()`](https://rdrr.io/r/base/factor.html)). The levels of this
`factor` have to be identical to that non-`NULL` element `family$cats`.

Currently, `object = NULL` (i.e., a `datafit`; see section "Value") is
not supported in case of the latent projection.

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

# Define the reference model object explicitly:
ref <- get_refmodel(fit)
print(class(ref)) # gives `"refmodel"`
#> [1] "refmodel"
# Now see, for example, `?varsel`, `?cv_varsel`, and `?project` for
# possible post-processing functions. Most of the post-processing functions
# call get_refmodel() internally at the beginning, so you will rarely need
# to call get_refmodel() yourself.

# A custom reference model object which may be used in a variable selection
# where the candidate predictors are not a subset of those used for the
# reference model's predictions:
ref_cust <- init_refmodel(
  fit,
  data = dat_gauss,
  formula = y ~ X6 + X7,
  family = gaussian(),
  cvfun = function(folds) {
    kfold(
      fit, K = max(folds), save_fits = TRUE, folds = folds, cores = 1
    )$fits[, "fit"]
  },
  dis = as.matrix(fit)[, "sigma"],
  cvrefbuilder = function(cvfit) {
    init_refmodel(cvfit,
                  data = dat_gauss[-cvfit$omitted, , drop = FALSE],
                  formula = y ~ X6 + X7,
                  family = gaussian(),
                  dis = as.matrix(cvfit)[, "sigma"],
                  called_from_cvrefbuilder = TRUE)
  }
)
# Now, the post-processing functions mentioned above (for example,
# varsel(), cv_varsel(), and project()) may be applied to `ref_cust`.
```
