
## The benefit for users is not described in plain words

The website describes the package in one sentence:

> The R package projpred performs the projection predictive variable selection for various regression models.

This sentence does not help a reader who does not know what a projection
predictive variable selection is. It would be good to describe a problem that
users have, and how projpred helps with it. The introduction of
`projpred.Rmd` could start with the same sentence.

## Predictive performance plot: `plot(cvvs, ...)`

### API design: values of the `deltas` argument

The argument `deltas` takes values of two types: `logical` (`TRUE`, `FALSE`)
and `character` (`"mixed"`). This is a bit unfortunate. I suggest using one
set of named values, for example `deltas = c("none", "all", "uncertainty")`.
`TRUE` and `FALSE` could still be accepted for some time, with a deprecation
warning.

### Visualisation

#### y-axis

The y-axis title is "Value". Only the facet strip on the right shows the name
of the statistic (e.g., `mlpd`), and this strip is easy to miss. My
suggestions:

+ For `deltas = "none"`: use the name of the statistic as the y-axis title
  (e.g., "MLPD"). Subtitle: "Bars: 68.3% interval of the MLPD."
+ For `deltas = "uncertainty"` (currently `"mixed"`): the points show the
  actual values, but the bars show the uncertainty of the difference to the
  reference model. The y-axis title should say both, e.g., "MLPD (bars:
  difference vs. reference model)". Subtitle: "Bars: 68.3% interval of the
  MLPD difference vs. the reference model."
+ For more than one statistic: move the facet strips to the left
  (`facet_grid(..., switch = "y")`) and use them as y-axis titles (see
  [appendix, two statistics](review/appendix_plot_vsel.html#two-stats)).

#### x-axis

The x-axis has three rows of tick labels and a title with three lines. My
suggestions:

+ Show the submodel size on a secondary x-axis at the top, with the title
  "Submodel size".
+ Show the added predictor and the CV ranking proportion on the bottom x-axis,
  with the title "Added predictor (CV ranking proportion)".

Current and suggested layout for one statistic:

![Current and suggested layout of plot.vsel()](review/plot_vsel_summary.png)

The [appendix](review/appendix_plot_vsel.html) shows all cases (three values
of `deltas`, one and two statistics), rendered from the suggested code
(source: [appendix_plot_vsel.Rmd](review/appendix_plot_vsel.Rmd)).


## Summary output: `print(cvvs)` and `summary(cvvs, ...)`

The current output of summary cvvs is very long with a lot of descriptive
text.
<details>
<summary>Current output (from <code>projpred.Rmd</code>)</summary>

```
Family: gaussian 
Link function: identity 

Formula: y ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10 + X11 + 
    X12 + X13 + X14 + X15 + X16 + X17 + X18 + X19 + X20
Observations: 100
Projection method: traditional
CV method: PSIS-LOO CV with search included (i.e., fold-wise searches)
Search method: forward
Maximum submodel size for the search: 12
Number of projected draws in the search: 20 (from clustered projection)
Number of projected draws in the performance evaluation: 400
Argument `refit_prj`: TRUE

Submodel performance evaluation summary with `deltas = TRUE` and `cumulate = FALSE`:
 size ranking_fulldata cv_proportions_diag   mlpd mlpd.lower mlpd.upper
    0      (Intercept)                  NA -1.049    -1.1285     -0.969
    1               X1                0.93 -0.920    -1.0069     -0.833
    2              X14                0.93 -0.626    -0.7020     -0.549
    3              X20                0.98 -0.534    -0.6026     -0.466
    4               X5                0.96 -0.399    -0.4684     -0.330
    5               X3                0.97 -0.188    -0.2485     -0.128
    6               X6                1.00 -0.054    -0.0977     -0.010
    7               X8                1.00  0.029     0.0043      0.053
    8              X11                1.00  0.047     0.0352      0.059
    9              X10                0.35  0.031     0.0200      0.041
   10              X15                0.30  0.021     0.0114      0.032
   11               X7                0.25  0.016     0.0072      0.024
   12               X4                0.18  0.014     0.0078      0.020

Reference model performance evaluation summary with `deltas = TRUE`:
      mlpd mlpd.lower mlpd.upper 
         0          0          0
```

</details>

Things I noticed in the current output:

+ The interval level (68.3%) is not shown anywhere.
+ The column names are internal names (`ranking_fulldata`,
  `cv_proportions_diag`).
+ The number of decimals differs between columns (3 in `mlpd`, 4 in
  `mlpd.lower`), because `print.data.frame()` applies `digits` per column.

I would suggest that we differentiate between a short output from
`print.vsel()` and a long output from `summary.vsel()`.
No new function or argument is needed, only the two existing print methods
change. The numbers below are from `projpred.Rmd`. The reference model MLPD
comes from a rerun of the vignette with `deltas = FALSE`.

Suggested short output, `print(cvvs)` (21 lines):

```
Projection predictive variable selection
Gaussian model (identity link), 100 observations, 20 candidate predictors
PSIS-LOO CV with a search in each fold, forward search

Reference model: MLPD = -1.458, 68.3% interval [-1.521, -1.396]

Submodels: MLPD difference vs. reference model (68.3% interval)
 size  added predictor  CV proportion (%)    mlpd  mlpd.lower  mlpd.upper
    0  Intercept                      -  -1.049      -1.129      -0.969
    1  X1                            93  -0.920      -1.007      -0.833
    2  X14                           93  -0.626      -0.702      -0.549
    3  X20                           98  -0.534      -0.603      -0.466
    4  X5                            96  -0.399      -0.468      -0.330
    5  X3                            97  -0.188      -0.249      -0.128
    6  X6                           100  -0.054      -0.098      -0.010
    7  X8                           100   0.029       0.004       0.053
    8  X11                          100   0.047       0.035       0.059
    9  X10                           35   0.031       0.020       0.041
   10  X15                           30   0.021       0.011       0.032
   11  X7                            25   0.016       0.007       0.024
   12  X4                            18   0.014       0.008       0.020

Settings: summary(x). Size heuristic: suggest_size().
```

Suggested long output, `summary(cvvs, ...)`. The settings are grouped, and
the argument name is given in parentheses where it helps. The table is the
same as in the short output:

```
Projection predictive variable selection

Model
  Family:        gaussian (identity link)
  Formula:       y ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10 +
                   X11 + X12 + X13 + X14 + X15 + X16 + X17 + X18 + X19 +
                   X20
  Candidates:    20 predictor terms
  Observations:  100

Selection settings
  Projection:    traditional
  CV:            PSIS-LOO CV, search in each fold (validate_search = TRUE)
  Search:        forward, up to submodel size 19
  Draws:         20 in the search (clustered), 400 in the evaluation
                 (refitted, refit_prj = TRUE)

Reference model: MLPD = -1.458, 68.3% interval [-1.521, -1.396]

Submodels: MLPD difference vs. reference model (68.3% interval)
 size  added predictor  CV proportion (%)    mlpd  mlpd.lower  mlpd.upper
    0  Intercept                      -  -1.049      -1.129      -0.969
  ...
   12  X4                            18   0.014       0.008       0.020

Size heuristic: suggest_size().
```

## `digits` in  `print(smmry, digits = 2)`

The output seems to not adhere to the digits = 2 argument in the projpred.Rmd