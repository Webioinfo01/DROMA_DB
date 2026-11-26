// Rank sums for a fixed event against many drug response rows.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <algorithm>
#include <vector>

struct Response {
  double value;
  bool recorded;
};

extern "C" SEXP dromas_row_event_ranks(SEXP matrix, SEXP event, SEXP minimum) {
  const int rows = Rf_nrows(matrix);
  const int cols = Rf_ncols(matrix);
  const int min_samples = Rf_asInteger(minimum);
  const double* values = REAL(matrix);
  const int* recorded = LOGICAL(event);
  std::vector<Response> observed(cols);

  SEXP out = PROTECT(Rf_allocVector(VECSXP, 4));
  SEXP n1 = PROTECT(Rf_allocVector(INTSXP, rows));
  SEXP n2 = PROTECT(Rf_allocVector(INTSXP, rows));
  SEXP rank_sum = PROTECT(Rf_allocVector(REALSXP, rows));
  SEXP ties = PROTECT(Rf_allocVector(REALSXP, rows));
  for (int i = 0; i < rows; ++i) {
    int count = 0;
    int n_recorded = 0;
    for (int j = 0; j < cols; ++j) {
      double value = values[i + static_cast<R_xlen_t>(j) * rows];
      if (!R_FINITE(value)) continue;
      observed[count++] = {value, recorded[j] == TRUE};
      n_recorded += recorded[j] == TRUE;
    }
    INTEGER(n1)[i] = n_recorded;
    INTEGER(n2)[i] = count - n_recorded;
    REAL(rank_sum)[i] = NA_REAL;
    REAL(ties)[i] = NA_REAL;
    if (n_recorded < min_samples || count - n_recorded < min_samples) continue;

    std::sort(observed.begin(), observed.begin() + count,
              [](const Response& a, const Response& b) { return a.value < b.value; });
    double sum = 0;
    double tie_sum = 0;
    int start = 0;
    while (start < count) {
      int end = start + 1;
      int group_recorded = observed[start].recorded;
      while (end < count && observed[end].value == observed[start].value) {
        group_recorded += observed[end].recorded;
        ++end;
      }
      sum += group_recorded * ((start + 1 + end) / 2.0);
      double size = end - start;
      tie_sum += size * size * size - size;
      start = end;
    }
    REAL(rank_sum)[i] = sum;
    REAL(ties)[i] = tie_sum;
  }

  SET_VECTOR_ELT(out, 0, n1);
  SET_VECTOR_ELT(out, 1, n2);
  SET_VECTOR_ELT(out, 2, rank_sum);
  SET_VECTOR_ELT(out, 3, ties);
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 4));
  SET_STRING_ELT(names, 0, Rf_mkChar("n1"));
  SET_STRING_ELT(names, 1, Rf_mkChar("n2"));
  SET_STRING_ELT(names, 2, Rf_mkChar("rank_sum"));
  SET_STRING_ELT(names, 3, Rf_mkChar("ties"));
  Rf_setAttrib(out, R_NamesSymbol, names);
  UNPROTECT(6);
  return out;
}
