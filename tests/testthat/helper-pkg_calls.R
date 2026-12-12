# Evaluates `expr` and counts the calls of function `fun` of package `pkg`.
# Returns the value of `expr` and the count.
with_pkg_call_count <- function(expr, fun, pkg) {
  calls <- new.env()
  calls$n <- 0L
  ns <- asNamespace(pkg)
  suppressMessages(trace(
    fun, where = ns, print = FALSE,
    tracer = bquote(assign("n", get("n", envir = .(calls)) + 1L,
                           envir = .(calls)))
  ))
  on.exit(suppressMessages(untrace(fun, where = ns)), add = TRUE)
  value <- expr
  return(list(value = value, n = calls$n))
}
