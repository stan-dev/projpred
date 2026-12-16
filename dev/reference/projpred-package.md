# Projection predictive feature selection

The R package projpred performs the projection predictive variable (or
"feature") selection for various regression models. We recommend to read
the `README` file (available with enhanced formatting
[online](https://mc-stan.org/projpred/)) and the main vignette
(`topic = "projpred"`, but also available
[online](https://mc-stan.org/projpred/articles/projpred.html)) before
continuing here.

## Terminology

Throughout the whole package documentation, we use the term "submodel"
for all kinds of candidate models onto which the reference model is
projected. For custom reference models, the candidate models don't need
to be actual *sub*models of the reference model, but in any case (even
for custom reference models), the candidate models are always actual
*sub*models of the full
[`formula`](https://rdrr.io/r/stats/formula.html) used by the search
procedure. In this regard, it is correct to speak of *sub*models, even
in case of a custom reference model.

The following model type abbreviations will be used at multiple places
throughout the documentation: GLM (generalized linear model), GLMM
(generalized linear multilevel—or "mixed"—model), GAM (generalized
additive model), and GAMM (generalized additive multilevel—or
"mixed"—model). Note that the term "generalized" includes the Gaussian
family as well.

## Draw-wise divergence minimizers

For the projection of the reference model onto a submodel, projpred
currently relies on the following functions as draw-wise divergence
minimizers (in other words, these are the workhorse functions employed
by projpred's internal default `div_minimizer` functions, see
[`init_refmodel()`](https://mc-stan.org/projpred/dev/reference/refmodel-init-get.md)):

- Submodel without multilevel or additive terms:

  - For the traditional (or latent) projection (or the augmented-data
    projection in case of the
    [`binomial()`](https://rdrr.io/r/stats/family.html) or
    [`brms::bernoulli()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
    family): An internal C++ function which basically serves the same
    purpose as [`lm()`](https://rdrr.io/r/stats/lm.html) for the
    [`gaussian()`](https://rdrr.io/r/stats/family.html) family and
    [`glm()`](https://rdrr.io/r/stats/glm.html) for all other families.
    For the negative binomial family, projpred alternates the fit of
    this function (with the shape fixed) with a Newton search for the
    shape. The returned object inherits from class `subfit`. Possible
    tuning parameters for this internal C++ function are: `regul`
    (amount of ridge regularization; default: `1e-4`), `thresh_conv`
    (convergence threshold; default: `1e-7`, but not used in case of the
    Gaussian family with identity link), `qa_updates_max` (maximum
    number of quadratic approximation updates; default: `100`, but fixed
    to `1` in case of the Gaussian family with identity link),
    `ls_iter_max` (maximum number of line search iterations; default:
    `30`, but fixed to `1` in case of the Gaussian family with identity
    link), `normalize` (single logical value indicating whether to scale
    the predictors internally with the returned regression coefficient
    estimates being back-adjusted appropriately; default: `TRUE`),
    `beta0_init` (single numeric value giving the starting value for the
    intercept at centered predictors; default: `0`, but for the negative
    binomial family the link function of the weighted mean response,
    minus the weighted mean offset), and `beta_init` (numeric vector
    giving the starting values for the regression coefficients; default:
    vector of `0`s).

  - For the augmented-data projection:
    [`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html) (the
    returned object inherits from class `polr`) for the
    [`brms::cumulative()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
    family or
    [`rstanarm::stan_polr()`](https://mc-stan.org/rstanarm/reference/stan_polr.html)
    fits,
    [`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html)
    (the returned object inherits from class `multinom`) for the
    [`brms::categorical()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
    family.

- Submodel with multilevel but no additive terms:

  - For the traditional (or latent) projection (or the augmented-data
    projection in case of the
    [`binomial()`](https://rdrr.io/r/stats/family.html) or
    [`brms::bernoulli()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
    family): [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)
    (the returned object inherits from class `lmerMod`) for the
    [`gaussian()`](https://rdrr.io/r/stats/family.html) family,
    [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) (the
    returned object inherits from class `glmerMod`) for all other
    families. Exception: for the
    [`gaussian()`](https://rdrr.io/r/stats/family.html) family with the
    identity link (also in the latent projection), if all group-level
    terms are random intercepts `(1 | <group>)`, projpred fits all
    projected draws at once by penalized least squares (the returned
    objects inherit from class `projpred_mlvl`). One penalty for each
    grouping variable serves all draws; it minimizes the restricted
    maximum likelihood (REML) criterion summed over the draws. With one
    draw and without the ridge of argument `regul`, the fit is that of
    [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html). The
    group-level standard deviation of a draw (for new group levels and
    for
    [`as.matrix.projection()`](https://mc-stan.org/projpred/dev/reference/as.matrix.projection.md))
    is the root mean square of its group-level effects plus their mean
    conditional variance. In the monotonic projection of `mo()` terms
    (see section "Monotonic terms" in
    [`init_refmodel()`](https://mc-stan.org/projpred/dev/reference/refmodel-init-get.md)),
    a draw whose solution is not monotonic is solved again with the sign
    constraint, at the same penalties. If this solution fails, each draw
    gets the constrained fit of
    [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html). projpred
    uses the fits described next (at one relative covariance factor, or
    draw-wise fits of
    [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)) instead if
    the submodel has offsets or no intercept, a grouping that is not a
    variable name (for example `(1 | a:b)`), missing values, a
    rank-deficient model matrix, more than 500 group levels in total, a
    grouping variable with a level for each observation or no degrees of
    freedom for the residual variance, if `...` contains arguments of
    [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html), if `regul`
    is below `1e-6`, or if global option `projpred.mlvl_fixed_basis` is
    `FALSE` (or global option `projpred.PQL` is `TRUE` or global option
    `projpred.gaussian_not_as_generalized` is `FALSE`). For the other
    submodels of the [`gaussian()`](https://rdrr.io/r/stats/family.html)
    family with the identity link (also in the latent projection), for
    example with group-level slopes `(x | <group>)` (correlated or not),
    projpred finds one relative covariance factor (parameter `theta` of
    lme4) for all projected draws: it minimizes the REML criterion of
    [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) summed over
    the draws. Each draw gets the fit of
    [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) at this
    factor (the returned objects inherit from class `lmerMod`). The
    covariance matrix of the group-level effects of a term in a draw
    (for new group levels and for
    [`as.matrix.projection()`](https://mc-stan.org/projpred/dev/reference/as.matrix.projection.md))
    is the mean of the outer products of the effects of the group levels
    plus their mean conditional covariance matrix, as the SD of the fits
    above. (The covariance matrix of
    [`lme4::VarCorr()`](https://rdrr.io/pkg/nlme/man/VarCorr.html) has
    no stable value if the submodel nearly reproduces the projected
    draws.) projpred fits each draw with
    [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) instead if
    the submodel has offsets, missing values, more than 3000 group-level
    coefficients or the monotonic projection of `mo()` terms, if `...`
    contains arguments of
    [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html), if lme4
    stops for the design of the submodel (for example for a grouping
    variable with a level for each observation), if the shared fit
    fails, or if global option `projpred.mlvl_fixed_basis` is `FALSE`
    (or global option `projpred.PQL` is `TRUE` or global option
    `projpred.gaussian_not_as_generalized` is `FALSE`). The sums over
    the projected draws (here, in the fits on a fixed basis above and in
    the fits of additive submodels below) weight each draw by its weight
    (for clustered draws, the cluster weight). Exception also for the
    [`binomial()`](https://rdrr.io/r/stats/family.html) family with the
    logit link and the
    [`poisson()`](https://rdrr.io/r/stats/family.html) family with the
    log link, if all group-level terms are random intercepts
    `(1 | <group>)`, projpred uses its own fit (the returned object
    inherits from class `projpred_mlvl`). This fit minimizes the Laplace
    approximation of
    [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) (with
    `nAGQ = 1`), without rounding non-integer responses. projpred uses
    [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) instead
    if the fit does not converge, if the submodel formula has an offset
    term, if the submodel has a rank-deficient model matrix or more than
    500 group levels in total, if `...` contains arguments of
    [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) (for
    example `control` or `nAGQ`), or if global option
    `projpred.mlvl_laplace` is `FALSE`. After a fit that does not
    converge, the
    [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) fit is
    returned as class `projpred_mlvl`, too.
    [`as_glmerMod()`](https://mc-stan.org/projpred/dev/reference/as_glmerMod.md)
    converts an object of class `projpred_mlvl` to class `glmerMod`. For
    [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html), projpred
    uses `control = lme4::glmerControl(optimizer = "bobyqa")`, so both
    optimization stages use BOBYQA. A `control` argument in `...`
    replaces this default in the first fit. After some lme4 errors,
    projpred refits with its own settings and ignores this `control`.
    lme4 versions before 2.1-1 evaluate the objective of
    [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) for the
    [`binomial()`](https://rdrr.io/r/stats/family.html) and the
    [`poisson()`](https://rdrr.io/r/stats/family.html) family with
    rounding: they round non-integer binomial responses and weights, and
    the objective is infinite for non-integer Poisson responses (then
    the group-level standard deviations stay at their start values).
    With these lme4 versions, projpred passes a copy of these families
    with another name (ending in `_projpred`) and an `aic` function
    without rounding. The submodel fits then have this family name, so
    for example
    [`lme4::simulate.merMod()`](https://rdrr.io/pkg/lme4/man/simulate.merMod.html)
    does not work for them.

  - For the augmented-data projection:
    [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html) (the
    returned object inherits from class `clmm`) for the
    [`brms::cumulative()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
    family,
    [`mclogit::mblogit()`](https://melff.github.io/mclogit/reference/mblogit.html)
    (the returned object inherits from class `mmblogit`) for the
    [`brms::categorical()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
    family. Exception: for the
    [`brms::cumulative()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
    family, if the only group-level term is a random intercept
    `(1 | <group>)`, projpred uses its own fit (the returned object
    inherits from classes `projpred_mlvl_cumul` and `projpred_mlvl`).
    This fit minimizes the Laplace approximation that
    [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html) uses,
    for the links of
    [`brms::cumulative()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
    (`logit`, `probit`, `probit_approx`, `cloglog`, `cauchit`). projpred
    uses [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html)
    instead if the fit does not converge, if the submodel formula has an
    offset term, if the submodel has a rank-deficient model matrix, if
    `...` contains arguments of
    [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html) or of
    its optimizers (for example `method` or `control`), or if global
    option `projpred.mlvl_laplace` is `FALSE`. After a fit that does not
    converge, the
    [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html) fit
    is returned as class `projpred_mlvl_cumul`, too. For
    [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html) with
    a single group-level term `(1 | <group>)`, projpred uses
    `method = "ucminf"` and `grad = "forward"` (see
    [`ordinal::clmm.control()`](https://rdrr.io/pkg/ordinal/man/clmm.control.html)).
    If this fit fails or does not converge, projpred refits with the
    default settings of
    [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html). An
    argument `method` or `control` in `...` replaces this default. For
    the `cloglog` and `loglog` links, projpred always uses
    `useMatrix = TRUE` (see
    [`ordinal::clmm.control()`](https://rdrr.io/pkg/ordinal/man/clmm.control.html))
    and does not use `ucminf()`. The code of
    [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html) for a
    single group-level term uses the other of these two links. For the
    [`brms::categorical()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
    family, projpred only supports `catCov = "free"` (see
    [`mclogit::mblogit()`](https://melff.github.io/mclogit/reference/mblogit.html)).

- Submodel without multilevel but additive terms, with the
  [`gaussian()`](https://rdrr.io/r/stats/family.html) family and the
  identity link (also in the latent projection), without offsets or
  arguments for [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html)
  in `...`: projpred's own penalized least-squares fit on a fixed basis
  (see global option `projpred.smooth_fixed_basis` in section "Global
  options"), for all projected draws at once (class `subfit_smooth`;
  argument `regul` as for the GLM submodels). A `regul` below `1e-6` or
  a missing value in the projected responses gives fits of
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) instead.

- Other submodels without multilevel but additive terms:
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) (the returned
  object inherits from class `gam`). projpred uses the default `method`
  of [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html). For the
  [`poisson()`](https://rdrr.io/r/stats/family.html) family, the
  responses of the traditional projection are not integers. Then
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) with
  `method = "REML"` or `method = "ML"` stops with an error. Such a
  `method` can come from `...` or (mgcv \>= 1.9-5) from global option
  `mgcv.gam.method`.

- Submodel with multilevel and additive terms:
  [`gamm4::gamm4()`](https://rdrr.io/pkg/gamm4/man/gamm4.html) (within
  projpred, the returned object inherits from class `gamm4`). For the
  [`binomial()`](https://rdrr.io/r/stats/family.html) and the
  [`poisson()`](https://rdrr.io/r/stats/family.html) family, projpred
  passes the same family as to
  [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) (see
  above). Exception: for the
  [`gaussian()`](https://rdrr.io/r/stats/family.html) family with the
  identity link (also in the latent projection), if all group-level
  terms are random intercepts `(1 | <group>)` and each smooth term has
  one penalty matrix (for example `s()` with one penalty matrix; not
  `t2()` or `bs = "fs"`), projpred fits all projected draws at once by
  penalized least squares on the smooth bases of
  [`mgcv::smoothCon()`](https://rdrr.io/pkg/mgcv/man/smoothCon.html)
  (for the data of the fit, without the observations with weight 0) and
  the indicators of the group levels (the returned objects inherit from
  class `projpred_gamm_fixed`). One penalty for each smooth (for a
  factor `by` variable, for each level) and each grouping variable
  serves all draws; it minimizes the REML criterion summed over the
  draws. With one draw and without the ridge of argument `regul`, the
  fit is the REML fit of
  [`gamm4::gamm4()`](https://rdrr.io/pkg/gamm4/man/gamm4.html). For the
  other submodels of this family and link (for example with group-level
  slopes, `t2()` terms, factor smooths (`bs = "fs"`), no intercept or
  more than 500 group levels in total, or if `regul` is below `1e-6` or
  the optimization of the penalties fails), projpred finds one relative
  covariance factor for all draws, as for the submodels without additive
  terms above, and each draw gets the fit of
  [`gamm4::gamm4()`](https://rdrr.io/pkg/gamm4/man/gamm4.html) at this
  factor (the returned objects inherit from class `gamm4`; the
  covariance matrices of the group-level effects are those above).
  projpred fits each draw with
  [`gamm4::gamm4()`](https://rdrr.io/pkg/gamm4/man/gamm4.html) instead
  if the submodel has offsets, missing values, a rank-deficient
  unpenalized part (the parametric terms and the null spaces of the
  smooth terms) or more than 3000 group-level coefficients (including
  the random columns of the smooth terms), if `...` contains arguments
  of [`gamm4::gamm4()`](https://rdrr.io/pkg/gamm4/man/gamm4.html) or
  [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html), if gamm4 or
  lme4 stops for the design of the submodel, if the shared fit fails, or
  if global option `projpred.mlvl_fixed_basis` or
  `projpred.smooth_fixed_basis` is `FALSE` (or global option
  `projpred.PQL` is `TRUE` or global option
  `projpred.gaussian_not_as_generalized` is `FALSE`).

- Offsets: the submodels are fitted with the offsets of the reference
  model to its predicted means with offsets (for the augmented-data
  projection, to its predicted probabilities with offsets). This
  minimizes the Kullback-Leibler divergence from the reference model.
  For the [`gaussian()`](https://rdrr.io/r/stats/family.html) family
  with the identity link and for the latent projection, the fit without
  offsets gives the same coefficients, so projpred omits the offsets
  there. All offsets must be finite.

## Verbosity, messages, warnings, errors

Global option `projpred.verbose` may be used for specifying the value
passed to argument `verbose` of
[`project()`](https://mc-stan.org/projpred/dev/reference/project.md),
[`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md), and
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md).

By default, projpred catches messages and warnings from the draw-wise
divergence minimizers and throws their unique collection after
performing all draw-wise divergence minimizations (i.e., draw-wise
projections). This can be deactivated by setting global option
`projpred.warn_proj_drawwise` to `FALSE`.

Furthermore, by default, projpred checks the convergence of the
draw-wise divergence minimizers and throws a warning if any seem to have
not converged. This warning is thrown after the warning message from
global option `projpred.warn_proj_drawwise` (see above) and can be
deactivated by setting global option `projpred.check_convergence` to
`FALSE`.

## Parallelization

projpred can run two kinds of computations in parallel: the fold-wise
computations of
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
(the *CV* parallelization, activated via argument `parallel` of
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md),
which in turn can be controlled via global option
`projpred.parallel_cv`) and the projections of the single draws (or
clusters) of the reference model onto a submodel (the *projection*
parallelization, see below).

Both use the parallel workers of the current plan of the future package,
e.g., `future::plan(future.mirai::mirai_multisession, workers = 4)` from
the future.mirai package or
`future::plan(future::multisession, workers = 4)`. In our experiments
with 8 workers, the first parallel call with the workers of future.mirai
was faster than with those of
[`future::multisession`](https://future.futureverse.org/reference/multisession.html),
and the workers of future.mirai returned big results faster (see the
projection parallelization below). So we recommend the workers of
future.mirai. With the sequential plan of future (the default), a
parallel run is not possible, so projpred then runs sequentially and
throws a warning. The workers must be able to load the same projpred
installation as the main R session; projpred checks this. (If the main R
session uses projpred via
[`pkgload::load_all()`](https://pkgload.r-lib.org/reference/load_all.html)
or `devtools::load_all()`, the workers need to load the same source
directory in the same way.) The parallelization is not tested on
Windows.

The projection parallelization is controlled by global option
`projpred.parallel_proj_trigger`: the number of projected draws below
which the projections of the draws are not run in parallel (even if
parallel workers are set up). Such a "trigger" threshold exists because
of the computational overhead of a parallelization. By default, the
projection parallelization is turned off, which can also be achieved by
supplying `Inf` (or `NULL`) to option `projpred.parallel_proj_trigger`.
The projection parallelization is mainly useful for submodels with
multilevel or additive terms: for most other submodels, projpred fits
all projected draws in a single call, which does not run in parallel. It
is useful for
[`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md),
[`project()`](https://mc-stan.org/projpred/dev/reference/project.md),
and
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
without fold-wise computations; with the CV parallelization, the workers
do not run the projections of their folds in parallel. Note that the
fitted submodel objects of multilevel and additive submodels are quite
big, which—when running in parallel—may lead to excessive memory usage
which in turn may crash the R session (on Unix systems, setting an
appropriate memory limit via
[`unix::rlimit_as()`](https://rdrr.io/pkg/unix/man/rlimit.html) may
avoid crashing the whole machine). The workers also need time to return
these objects to the main R session: in our experiments with 16 workers
of
[`future::multisession`](https://future.futureverse.org/reference/multisession.html),
this took longer than a sequential run, whereas 16 workers of
future.mirai gave a clear speedup. So for the projection
parallelization, we recommend the workers of future.mirai.

In the fold-wise computations of
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md),
each CV fold has its own random number stream (L'Ecuyer-CMRG), which
projpred derives from the random number generator of the main R session,
with and without the CV parallelization. So for a given seed, the
results depend neither on argument `parallel`, nor on the number of
workers, nor on the plan of the future package.

A function goes to a parallel worker with its enclosing environments up
to, but not including, the global environment. So if a function of a
custom reference model is defined in a script and uses other objects of
the global environment, the workers need these objects. If the globals
package is installed, projpred finds them from the code of such
functions and sends them to the workers. This cannot find objects whose
names the code creates at run time (e.g., with
[`get()`](https://rdrr.io/r/base/get.html)). Global option
`projpred.export_to_workers` may be set to a character vector of names
of such objects, to export them from the global environment to the
parallel workers as well. Setting that option to `FALSE` turns off any
export of objects of the global environment.

During parallelization (either of the projection or the CV), progression
updates can be received via the progressr package, e.g., by calling
`progressr::handlers(global = TRUE)` before running the projection or
the CV in parallel. The projpred package also offers the global option
`projpred.use_progressr` for controlling whether to use the progressr
package (`TRUE` or `FALSE`), but since that global option defaults to
`requireNamespace("progressr", quietly = TRUE) && interactive()`, it
usually does not need to be set by the user. Messages and warnings from
the workers are shown in the main R session.

## Monotonic terms

Global option `projpred.mo_monotone` (`NA`, `TRUE`, or `FALSE`; default
`NA`) controls whether the projected effects of monotonic terms `mo()`
are monotonic. With the default, they are monotonic; an additive
submodel without a constrained fit on a fixed basis gets an
unconstrained projection and a message. See section "Monotonic terms" in
[`init_refmodel()`](https://mc-stan.org/projpred/dev/reference/refmodel-init-get.md)
and
[`mo_effects()`](https://mc-stan.org/projpred/dev/reference/mo_effects.md).

## Multilevel models: "Integrating out" group-level effects

In case of multilevel models, projpred offers two global options for
"integrating out" group-level effects: `projpred.mlvl_pred_new` and
`projpred.mlvl_proj_ref_new`. When setting `projpred.mlvl_pred_new` to
`TRUE` (default is `FALSE`), then at *prediction* time, projpred will
treat group levels existing in the training data as *new* group levels,
implying that their group-level effects are drawn randomly from a
(multivariate) Gaussian distribution. This concerns both, the reference
model and the (i.e., any) submodel. Furthermore, setting
`projpred.mlvl_pred_new` to `TRUE` causes
[`as.matrix.projection()`](https://mc-stan.org/projpred/dev/reference/as.matrix.projection.md)
and
[`as_draws_matrix.projection()`](https://mc-stan.org/projpred/dev/reference/as_draws_matrix.projection.md)
to omit the projected group-level effects (for the group levels from the
original dataset). When setting `projpred.mlvl_proj_ref_new` to `TRUE`
(default is `FALSE`), then at *projection* time, the reference model's
fitted values (that the submodels fit to) will be computed by treating
the group levels from the original dataset as *new* group levels,
implying that their group-level effects will be drawn randomly from a
(multivariate) Gaussian distribution (as long as the reference model is
a multilevel model, which—for custom reference models—does not need to
be the case). This also affects the latent response values for a latent
projection correspondingly. Setting `projpred.mlvl_pred_new` to `TRUE`
makes sense, e.g., when the prediction task is such that any group level
will be treated as a new one. Typically, setting
`projpred.mlvl_proj_ref_new` to `TRUE` only makes sense when
`projpred.mlvl_pred_new` is already set to `TRUE`. In that case, the
default of `FALSE` for `projpred.mlvl_proj_ref_new` ensures that at
projection time, the submodels fit to the best possible fitted values
from the reference model, and setting `projpred.mlvl_proj_ref_new` to
`TRUE` would make sense if the group-level effects should be integrated
out completely.

## Submodel with all terms of the reference model

If the submodel has all terms of the reference model, the projection is
replaced with the reference model results: Its predictive performance is
that of the reference model, and its value `ce` is the cross-entropy of
the projected reference draws with themselves. In
[`summary.vsel()`](https://mc-stan.org/projpred/dev/reference/summary.vsel.md),
a line below the table names this size, and in
[`plot.vsel()`](https://mc-stan.org/projpred/dev/reference/plot.vsel.md),
it is an open circle. For this size of a
[`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md) or
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
output,
[`project()`](https://mc-stan.org/projpred/dev/reference/project.md)
returns thinned draws of the reference model, not a projection, and
gives a warning.
[`proj_linpred()`](https://mc-stan.org/projpred/dev/reference/pred-projection.md),
[`proj_predict()`](https://mc-stan.org/projpred/dev/reference/pred-projection.md)
and
[`proj_epred()`](https://mc-stan.org/projpred/dev/reference/pred-projection.md)
then give the predictions of these draws.
[`as.matrix.projection()`](https://mc-stan.org/projpred/dev/reference/as.matrix.projection.md),
[`as_draws_matrix.projection()`](https://mc-stan.org/projpred/dev/reference/as_draws_matrix.projection.md)
and
[`mo_effects()`](https://mc-stan.org/projpred/dev/reference/mo_effects.md)
stop for this output: use the parameter draws of the reference model
fit.
[`project()`](https://mc-stan.org/projpred/dev/reference/project.md)
with argument `predictor_terms` always projects.

This does not apply to a reference model of class `datafit`, to custom
`search_terms` that do not give all terms of the reference model, and
with global option `projpred.mlvl_proj_ref_new` set to `TRUE` (for a
multilevel reference model). For a custom reference model (see
[`init_refmodel()`](https://mc-stan.org/projpred/dev/reference/refmodel-init-get.md)),
projpred cannot check whether the reference model predictions come from
the terms of the reference model formula. In that case, or to get the
projection onto the submodel with all search terms, set global option
`projpred.full_size_ref` to `FALSE` (default `TRUE`) before
[`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md) or
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md).
The `vsel` object keeps the setting.

## Lost signal in the latent projection

In the latent projection, the response-scale results of a submodel take
into account the latent signal of the reference model that the submodel
does not predict, as Gaussian noise on the latent scale (see argument
`latent_lost` of
[`extend_family()`](https://mc-stan.org/projpred/dev/reference/extend_family.md)).
Global option `projpred.latent_lost` sets the default of that argument
(`"draws"`, `"mean"` or `"none"`; default `"draws"`). The reference
model object keeps the setting. Global option
`projpred.latent_lost_nodes` (default `10`) sets the number of nodes of
the Gauss-Hermite quadrature.

## Memory usage

By setting the global option `projpred.run_gc` to `TRUE`, projpred will
call [`gc()`](https://rdrr.io/r/base/gc.html) at some places (e.g.,
after each size that the forward search passes through) to free up some
memory. These [`gc()`](https://rdrr.io/r/base/gc.html) calls are not
always necessary to reduce the peak memory usage, but they add runtime
(hence the default of `FALSE` for that global option).

During a call of
[`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md),
[`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md)
or [`project()`](https://mc-stan.org/projpred/dev/reference/project.md),
projpred caches the submodel formulas and model matrices per set of
predictor terms (for submodels without multilevel or additive terms).
Global option `projpred.proj_cache_mb` (default `512`) limits the size
of this cache, in units of 2^20 bytes as estimated by
[`utils::object.size()`](https://rdrr.io/r/utils/object.size.html). The
cache holds at most about twice this limit. The limit applies to each R
process, so forked parallel workers can each have a cache of this size.
Setting global option `projpred.proj_cache` to `FALSE` switches the
cache off. The cache changes only the runtime, not the results.

## Other notes

Global option `projpred.digits` controls arguments `digits` of
[`print.vselsummary()`](https://mc-stan.org/projpred/dev/reference/print.vselsummary.md)
and
[`print.vsel()`](https://mc-stan.org/projpred/dev/reference/print.vsel.md).

There are several global options to control arguments of
[`plot.vsel()`](https://mc-stan.org/projpred/dev/reference/plot.vsel.md)
and
[`plot.cv_proportions()`](https://mc-stan.org/projpred/dev/reference/plot.cv_proportions.md)
globally, see section "Usage" of the help pages of these two functions.

Global option `projpred.warn_L1_interactions` may be set to `FALSE` to
deactivate a warning that an L1 search selected an interaction term
before all involved lower-order interaction terms (including main-effect
terms) were selected (in which case the predictor ranking is
automatically modified by projpred so that the lower-order interaction
terms come before this interaction term).

Most examples are not executed when called via
[`example()`](https://rdrr.io/r/utils/example.html). To execute them,
their code has to be copied and pasted manually to the console.

## Functions

- [`init_refmodel()`](https://mc-stan.org/projpred/dev/reference/refmodel-init-get.md),
  [`get_refmodel()`](https://mc-stan.org/projpred/dev/reference/refmodel-init-get.md):

  For setting up an object containing information about the reference
  model, the submodels, and how the projection should be carried out.
  Explicit calls to
  [`init_refmodel()`](https://mc-stan.org/projpred/dev/reference/refmodel-init-get.md)
  and
  [`get_refmodel()`](https://mc-stan.org/projpred/dev/reference/refmodel-init-get.md)
  are only rarely needed.

- [`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md),
  [`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md):

  For running the *search* part and the *evaluation* part for a
  projection predictive variable selection, possibly with
  cross-validation (CV).

- [`summary.vsel()`](https://mc-stan.org/projpred/dev/reference/summary.vsel.md),
  [`print.vsel()`](https://mc-stan.org/projpred/dev/reference/print.vsel.md),
  [`plot.vsel()`](https://mc-stan.org/projpred/dev/reference/plot.vsel.md),
  [`suggest_size.vsel()`](https://mc-stan.org/projpred/dev/reference/suggest_size.md),
  [`ranking()`](https://mc-stan.org/projpred/dev/reference/ranking.md),
  [`cv_proportions()`](https://mc-stan.org/projpred/dev/reference/cv_proportions.md),
  [`plot.cv_proportions()`](https://mc-stan.org/projpred/dev/reference/plot.cv_proportions.md),
  [`performances()`](https://mc-stan.org/projpred/dev/reference/performances.md):

  For post-processing the results from
  [`varsel()`](https://mc-stan.org/projpred/dev/reference/varsel.md) and
  [`cv_varsel()`](https://mc-stan.org/projpred/dev/reference/cv_varsel.md).

- [`project()`](https://mc-stan.org/projpred/dev/reference/project.md):

  For projecting the reference model onto submodel(s). Typically, this
  follows the variable selection, but it can also be applied directly
  (without a variable selection).

- [`as.matrix.projection()`](https://mc-stan.org/projpred/dev/reference/as.matrix.projection.md)
  and
  [`as_draws_matrix.projection()`](https://mc-stan.org/projpred/dev/reference/as_draws_matrix.projection.md):

  For extracting projected parameter draws.

- [`proj_linpred()`](https://mc-stan.org/projpred/dev/reference/pred-projection.md),
  [`proj_predict()`](https://mc-stan.org/projpred/dev/reference/pred-projection.md):

  For making predictions from a submodel (after projecting the reference
  model onto it).

## See also

Useful links:

- <https://mc-stan.org/projpred/>

- <https://discourse.mc-stan.org>

- Report bugs at <https://github.com/stan-dev/projpred/issues/>

## Author

**Maintainer**: Osvaldo Martin <aloctavodia@gmail.com>

Authors:

- Osvaldo Martin <aloctavodia@gmail.com>

- Juho Piironen <juho.t.piironen@gmail.com>

- Markus Paasiniemi

- Alejandro Catalina <alecatfel@gmail.com>

- Frank Weber

- Aki Vehtari

Other contributors:

- Jonah Gabry \[contributor\]

- Marco Colombo \[contributor\]

- Paul-Christian Bürkner \[contributor\]

- Hamada S. Badr \[contributor\]

- Brian Sullivan \[contributor\]

- Sölvi Rögnvaldsson \[contributor\]

- The LME4 Authors (see file 'LICENSE' for details) \[copyright holder\]

- Yann McLatchie \[contributor\]

- Juho Timonen \[contributor\]
