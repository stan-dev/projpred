#include <Rcpp.h>
#include <R_ext/Rdynload.h>

// R then finds the compiled functions only by their registered R objects and
// not by name. Rcpp::compileAttributes() adds the call of this function to
// R_init_projpred().
// [[Rcpp::init]]
void force_symbols(DllInfo *dll) {
  R_forceSymbols(dll, TRUE);
}
