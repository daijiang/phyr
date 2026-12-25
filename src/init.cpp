#include <Rcpp.h>
#include <R_ext/Rdynload.h>

// The compiled functions are called by their registered symbols only, not by
// name (R CMD check of R-devel asks for it)
// [[Rcpp::init]]
void phyr_force_symbols(DllInfo *dll) {
  R_forceSymbols(dll, TRUE);
}
