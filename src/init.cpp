#include <Rcpp.h>
#include <R_ext/Rdynload.h>

// Let R call the compiled functions only through their registered R objects
// (`.registration = TRUE` in NAMESPACE), not by name. The code that
// Rcpp::compileAttributes() generates calls this function in R_init_projpred().
// [[Rcpp::init]]
void force_symbols(DllInfo *dll) {
  R_forceSymbols(dll, TRUE);
}
