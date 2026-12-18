#' @param newdata Passed to argument `newdata` of the reference model's
#'   `extract_model_data` function (see [init_refmodel()]). Provides the
#'   predictor (and possibly also the response) data for the new (or old)
#'   observations. May also be `NULL` for using the original dataset. If not
#'   `NULL`, any `NA`s will trigger an error.
#' @param offsetnew Passed to argument `orhs` of the reference model's
#'   `extract_model_data` function (see [init_refmodel()]). Used to get the
#'   offsets for the new (or old) observations. If `newdata` is not `NULL` and
#'   `offsetnew` is `NULL`, an \pkg{rstanarm} reference model computes the
#'   offsets from the columns of `newdata`: the `offset()` terms of the formula
#'   and the expression of argument `offset` of the model-fitting function (for
#'   example `offset = log(exposure)`). This needs the variables of these terms
#'   in `newdata`. Supply `offsetnew` if argument `offset` of the model-fitting
#'   function was a numeric vector, or if the terms use objects that are not
#'   columns of the data or depend on all rows (for example `log(e) -
#'   mean(log(e))`). A \pkg{brms} reference model takes the offsets from the
#'   columns of `newdata` and currently ignores `offsetnew` (with a warning).
#' @param weightsnew Passed to argument `wrhs` of the reference model's
#'   `extract_model_data` function (see [init_refmodel()]). Used to get the
#'   weights for the new (or old) observations. If `newdata` is not `NULL` and
#'   `weightsnew` is `NULL`, an \pkg{rstanarm} reference model computes the
#'   weights from the columns of `newdata`: from the expression of argument
#'   `weights` of the model-fitting function (for example `weights = w`) or, for
#'   a 2-column binomial response, from the response columns (the numbers of
#'   trials). This needs the variables of these expressions in `newdata`. Supply
#'   `weightsnew` if argument `weights` of the model-fitting function was a
#'   numeric vector, or if the expression uses objects that are not columns of
#'   the data or depends on all rows (for example `w / mean(w)`). A \pkg{brms}
#'   reference model takes the weights (and the numbers of trials) from the
#'   columns of `newdata` and currently ignores `weightsnew` (with a warning).
