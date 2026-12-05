# Evaluates `expr` and counts the calls of proj_to_submodl() for a submodel
# with at least `nterms` terms (without the intercept). Returns the value of
# `expr` and the count.
with_full_prj_count <- function(expr, nterms) {
  calls <- new.env()
  calls$n <- 0L
  ns <- asNamespace("projpred")
  suppressMessages(trace(
    "proj_to_submodl", where = ns, print = FALSE,
    tracer = bquote({
      trms <- setdiff(unique(unlist(predictor_terms)), "1")
      if (count_terms_chosen(c("1", trms)) - 1L >= .(nterms)) {
        assign("n", get("n", envir = .(calls)) + 1L, envir = .(calls))
      }
    })
  ))
  on.exit(suppressMessages(untrace("proj_to_submodl", where = ns)),
          add = TRUE)
  value <- expr
  return(list(value = value, n = calls$n))
}
