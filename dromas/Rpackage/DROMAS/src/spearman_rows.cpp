// src/spearman_rows.cpp — row-wise Spearman against one anchor
//
// A screen correlates every row of a matrix with the same anchor over the
// samples the two share. stats::cor(t(x), y, "spearman",
// "pairwise.complete.obs") is correct but spends its time in R's generic
// ranking machinery: measured at ~1.3 s for 18,881 rows x 467 samples on a
// laptop, versus ~0.2 s here, single-threaded. The estimator is identical,
// value for value, to cor(): average ranks on each row's own complete-pair
// subset (the anchor re-ranked per row, which is what pairwise.complete.obs
// means), then Pearson on ranks.
//
// It also reports the per-row tie flag in the same pass, which replaces a
// second row-by-row R loop (.dromas_any_ties) on every screen.
//
// Contract shared with the R wrapper (.dromas_spearman_rows):
//   * a non-finite value (NA, NaN, Inf) is "missing" on either side;
//   * ranks are 1-based with average ties;
//   * rho is NA when a row has fewer than two complete pairs or when either
//     ranked vector is constant there;
//   * `tied` is TRUE when the row's present values or the anchor's values
//     over that row's present samples have duplicates — the flag that picks
//     the exact vs t-approximation p-value branch.
//
// The rank mean trick: average ties keep the sum 1..k, so both ranked
// vectors centre at (k+1)/2 without computing per-row means.
//
// Build note: a stale .o in src/ (pkgload::load_all compiles -O0) is
// silently reused by R CMD INSTALL, which only relinks. Delete src/*.o
// before installing, or the shipped library runs 4x slower than this code.

// The R headers must not remap names like `length` to Rf_* macros: those
// macros break the C++ standard library headers included below.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <algorithm>
#include <cmath>
#include <vector>

// Average ranks (1-based) of v[0..k) written to out[position]; returns TRUE
// when any tie group has size > 1. `order` is scratch space of size >= k.
static bool avg_ranks_sort(const std::vector<double>& v, int k,
                           std::vector<int>& order, std::vector<double>& out) {
  for (int t = 0; t < k; ++t) order[t] = t;
  std::sort(order.begin(), order.begin() + k,
            [&](int a, int b) { return v[a] < v[b]; });
  int start = 0;
  bool tied = false;
  while (start < k) {
    int end = start + 1;
    while (end < k && v[order[end]] == v[order[start]]) ++end;
    double avg = (start + 1 + end) / 2.0;
    if (end - start > 1) tied = true;
    for (int t = start; t < end; ++t) out[order[t]] = avg;
    start = end;
  }
  return tied;
}

// Average ranks of the anchor over the samples `pos[0..k)`, which are in
// anchor order (sorted by anchor value). Equal anchor values are then
// adjacent, so a tie block is a run of equal neighbours and no sort is
// needed: this is the same walk avg_ranks_sort does after its sort.
static bool anchor_ranks_in_order(const double* y, const std::vector<int>& pos,
                                  int k, std::vector<double>& out) {
  int start = 0;
  bool tied = false;
  while (start < k) {
    int end = start + 1;
    while (end < k && y[pos[end]] == y[pos[start]]) ++end;
    double avg = (start + 1 + end) / 2.0;
    if (end - start > 1) tied = true;
    for (int t = start; t < end; ++t) out[t] = avg;
    start = end;
  }
  return tied;
}

// .Call(dromas_row_spearman, x, y): x a numeric n x m matrix, y length m.
extern "C" SEXP dromas_row_spearman(SEXP x, SEXP y) {
  if (!Rf_isMatrix(x) || TYPEOF(x) != REALSXP)
    Rf_error("x must be a numeric matrix");
  if (TYPEOF(y) != REALSXP)
    Rf_error("y must be numeric");
  const int n = Rf_nrows(x);
  const int m = Rf_ncols(x);
  if (Rf_length(y) != m)
    Rf_error("y must have one value per column of x");

  SEXP rho = PROTECT(Rf_allocVector(REALSXP, n));
  SEXP cnt = PROTECT(Rf_allocVector(INTSXP, n));
  SEXP tied = PROTECT(Rf_allocVector(LGLSXP, n));
  const double* px = REAL(x);
  const double* py = REAL(y);

  // resize, not reserve: the loops below write through operator[] before
  // anything has been pushed, and writing into reserved-but-unconstructed
  // storage is undefined behaviour (it made a native result disagree with
  // the R fallback when the anchor carried a missing value).
  std::vector<double> vx(m), rx(m), ry(m);
  std::vector<int> pos(m), order(m), anchor_order(m);

  // The anchor is the same for every row, so order its finite samples by
  // value once. Walking that order, a row's present samples come out in
  // anchor order and their anchor ranks are a run-length walk
  // (anchor_ranks_in_order): one sort per row instead of two.
  //
  // Non-finite values are removed BEFORE the sort, not by the loop below:
  // with NA/NaN in the array, `py[a] < py[b]` and `py[b] < py[a]` are both
  // false, so the index tie-break made the comparator non-transitive
  // (value 2 < NA, NA < value 1, but value 2 > value 1). std::sort with an
  // invalid comparator has undefined behaviour and could leave the finite
  // values out of order, which produced rho = 0.5 where the correct answer
  // was 1.
  int m_finite = 0;
  for (int j = 0; j < m; ++j) {
    if (R_FINITE(py[j])) anchor_order[m_finite++] = j;
  }
  std::sort(anchor_order.begin(), anchor_order.begin() + m_finite,
            [&](int a, int b) {
              // a stable, total order on the finite doubles: -0.0 == 0.0
              if (py[a] < py[b]) return true;
              if (py[b] < py[a]) return false;
              return a < b;
            });

  for (int i = 0; i < n; ++i) {
    // complete pairs in anchor order: x and y both finite (column-major)
    int k = 0;
    for (int t = 0; t < m_finite; ++t) {
      const int j = anchor_order[t];
      const double v = px[i + (R_xlen_t)j * n];
      if (R_FINITE(v) && R_FINITE(py[j])) pos[k++] = j;
    }
    INTEGER(cnt)[i] = k;
    if (k < 2) {
      REAL(rho)[i] = NA_REAL;
      LOGICAL(tied)[i] = FALSE;
      continue;
    }
    vx.resize(k);
    for (int t = 0; t < k; ++t) vx[t] = px[i + (R_xlen_t)pos[t] * n];
    const bool row_tied = avg_ranks_sort(vx, k, order, rx);
    const bool anchor_tied = anchor_ranks_in_order(py, pos, k, ry);
    LOGICAL(tied)[i] = (row_tied || anchor_tied) ? TRUE : FALSE;

    // Pearson on ranks; both vectors average (k+1)/2 exactly
    const double mean = (k + 1) / 2.0;
    double sxx = 0, syy = 0, sxy = 0;
    for (int t = 0; t < k; ++t) {
      const double dx = rx[t] - mean, dy = ry[t] - mean;
      sxx += dx * dx;
      syy += dy * dy;
      sxy += dx * dy;
    }
    REAL(rho)[i] = (sxx == 0 || syy == 0) ? NA_REAL : sxy / std::sqrt(sxx * syy);
  }

  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(out, 0, rho);
  SET_VECTOR_ELT(out, 1, cnt);
  SET_VECTOR_ELT(out, 2, tied);
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 3));
  SET_STRING_ELT(names, 0, Rf_mkChar("rho"));
  SET_STRING_ELT(names, 1, Rf_mkChar("n"));
  SET_STRING_ELT(names, 2, Rf_mkChar("tied"));
  Rf_setAttrib(out, R_NamesSymbol, names);
  UNPROTECT(5);
  return out;
}

extern "C" SEXP dromas_row_event_ranks(SEXP, SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
  {"dromas_row_spearman", (DL_FUNC)&dromas_row_spearman, 2},
  {"dromas_row_event_ranks", (DL_FUNC)&dromas_row_event_ranks, 3},
  {NULL, NULL, 0}
};

extern "C" void R_init_DROMAS(DllInfo* dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
