# Evaluates `expr` and counts the calls of the function with the name `fun_nm`
# of package `pkg`. Returns the value of `expr` and the count.
with_pkg_call_count <- function(expr, fun_nm, pkg) {
  calls <- new.env()
  calls$n <- 0L
  ns <- asNamespace(pkg)
  suppressMessages(trace(
    fun_nm, where = ns, print = FALSE,
    tracer = bquote(assign("n", get("n", envir = .(calls)) + 1L,
                           envir = .(calls)))
  ))
  on.exit(suppressMessages(untrace(fun_nm, where = ns)), add = TRUE)
  value <- expr
  return(list(value = value, n = calls$n))
}
