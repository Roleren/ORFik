#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

// 0-based column subset of a codes matrix (all columns when cols_ is NULL), checked.
static std::vector<int> codon_dwell_cols(Nullable<IntegerVector> cols_, int ncol) {
  std::vector<int> col;
  if (cols_.isNull()) {
    for (int k = 0; k < ncol; k++) col.push_back(k);
  } else {
    IntegerVector cv(cols_);
    for (int k = 0; k < cv.size(); k++) {
      if (cv[k] == NA_INTEGER || cv[k] < 0 || cv[k] >= ncol) stop("codon_dwell: column index out of bounds");
      col.push_back(cv[k]);
    }
  }
  if (col.empty()) stop("codon_dwell: no columns");
  return col;
}

// Profiled-gene Poisson (conditional multinomial within gene) evaluation for codon_dwell().
//
// Model: E[y_gi] = mu_g * exp(eta_gi), eta_gi = sum_k beta[nf * k + c_ik - 1] (c_ik = 0 is the reference codon of
// offset k and adds nothing). mu_g is profiled out exactly: mu_g = n_g / sum_i exp(eta_gi), so the expected count is
// m_gi = n_g * p_gi with p_gi the within-gene softmax of eta. The design is implicit one-hot, stored as codes.
//
// codes  : raw matrix (all design positions x offsets), values 0..nf (0 = reference codon)
// rows   : 0-based design rows used in this fit, grouped by gene
// y      : counts, one per entry of rows
// starts : length G + 1, gene g owns rows[starts[g] .. starts[g + 1] - 1]
// beta   : length nf * offsets
// Returns the gradient (score summed over genes), the Hessian part sum_i m_gi x_i x_i' (lower triangle filled,
// symmetric), the per-gene expected feature sums scaled by sqrt(n_g) (P x G; the profiled Hessian is
// hessian_raw - xp %*% t(xp)), optionally the per-gene scores (P x G, for the gene-clustered sandwich), and the
// deviance and null (uniform within gene) deviance.
// threads: OpenMP threads (genes in parallel for the gradient/scores, chunks of positions for the Hessian; each thread
// keeps its own accumulators, summed at the end, so results do not depend on the thread count beyond rounding).
// cols_: optional 0-based columns of codes used as the offsets of this fit (default all), so several windows can be
// fitted from one design without copying codes.
// [[Rcpp::export]]
List codon_dwell_eval_cpp(RawMatrix codes, IntegerVector rows, NumericVector y,
                          IntegerVector starts, NumericVector beta, int nf,
                          bool hessian = true, bool scores = false, int threads = 1,
                          Nullable<IntegerVector> cols_ = R_NilValue) {
  const std::vector<int> col = codon_dwell_cols(cols_, codes.ncol());
  const int N = rows.size(), K = col.size(), G = starts.size() - 1;
  const int P = nf * K;
  const size_t NR = codes.nrow();
  if (y.size() != N || beta.size() != P || G < 1 || starts[G] != N)
    stop("codon_dwell_eval_cpp: incompatible inputs");
  const unsigned char* cd = RAW(codes);
  const int* rw = INTEGER(rows);
  const double* yy = REAL(y);
  const double* bb = REAL(beta);
  for (int i = 0; i < N; i++) if (rw[i] < 0 || (size_t)rw[i] >= NR)
    stop("codon_dwell_eval_cpp: row index out of bounds");

  for (int g = 0; g < G; g++) if (starts[g + 1] < starts[g]) stop("codon_dwell_eval_cpp: starts must be increasing");
  // codes <= nf is checked once per design on the R side (codon_dwell_check_design)
#ifdef _OPENMP
  const int nt = std::max(1, std::min(threads, omp_get_num_procs()));
#else
  const int nt = 1;
#endif
  std::vector<unsigned char> cc((size_t)N * K);
  std::vector<double> mu(N);
  NumericMatrix xp(hessian ? P : 0, hessian ? G : 0);
  NumericMatrix score(scores ? P : 0, scores ? G : 0);
  double* xp_ptr = hessian ? REAL(xp) : nullptr;
  double* score_ptr = scores ? REAL(score) : nullptr;
  std::vector<std::vector<double>> grt(nt, std::vector<double>(P, 0.0));
  std::vector<std::vector<double>> sgt(nt, std::vector<double>(P, 0.0));
  double dev = 0, dev0 = 0;
#ifdef _OPENMP
  #pragma omp parallel for num_threads(nt) schedule(dynamic, 8) reduction(+:dev,dev0)
#endif
  for (int g = 0; g < G; g++) {
#ifdef _OPENMP
    const int tid = omp_get_thread_num();
#else
    const int tid = 0;
#endif
    const int a = starts[g], b = starts[g + 1], m = b - a;
    if (m <= 0) continue;
    double n = 0, mx = -INFINITY;
    std::vector<double> ex(m);
    for (int i = a; i < b; i++) {
      double v = 0; n += yy[i];
      const size_t r = rw[i];
      for (int k = 0; k < K; k++) {
        unsigned char c = cd[r + NR * col[k]];
        cc[(size_t)i * K + k] = c;
        if (c) v += bb[nf * k + c - 1];
      }
      ex[i - a] = v; mx = std::max(mx, v);
    }
    double z = 0;
    for (int j = 0; j < m; j++) { ex[j] = std::exp(ex[j] - mx); z += ex[j]; }
    double* xg = hessian ? xp_ptr + (size_t)g * P : nullptr;
    double* sg = scores ? score_ptr + (size_t)g * P : sgt[tid].data();
    if (!scores) std::fill(sgt[tid].begin(), sgt[tid].end(), 0.0);
    for (int i = a; i < b; i++) {
      const double p = ex[i - a] / z, yi = yy[i];
      mu[i] = n * p;
      if (yi > 0) {
        dev += 2 * yi * (std::log(yi / n) - std::log(p));
        dev0 += 2 * yi * std::log(yi * m / n);
      }
      const double s = yi - mu[i];
      for (int k = 0; k < K; k++) {
        unsigned char c = cc[(size_t)i * K + k];
        if (c) { int id = nf * k + c - 1; if (hessian) xg[id] += p; sg[id] += s; }
      }
    }
    double* gr = grt[tid].data();
    for (int j = 0; j < P; j++) gr[j] += sg[j];
    if (hessian) { const double sn = std::sqrt(n); for (int j = 0; j < P; j++) xg[j] *= sn; }
  }
  NumericVector grad(P);
  for (int t = 0; t < nt; t++) for (int j = 0; j < P; j++) grad[j] += grt[t][j];
  if (!hessian) {
    return List::create(_["gradient"] = grad, _["score"] = score,
                        _["deviance"] = dev, _["null_deviance"] = dev0);
  }
  // Hessian sum_i mu_i x_i x_i': accumulated per chunk of positions and per offset pair, into contiguous
  // (nf + 1) x (nf + 1) blocks (slot 0 = reference, discarded), so updates stay in cache.
  const int B1 = nf + 1, BB = B1 * B1, NP = K * (K + 1) / 2, CH = 16384;
  const int nch = (N + CH - 1) / CH;
  std::vector<std::vector<double>> ht(nt);
#ifdef _OPENMP
  #pragma omp parallel num_threads(nt)
#endif
  {
#ifdef _OPENMP
    const int tid = omp_get_thread_num();
#else
    const int tid = 0;
#endif
    std::vector<double>& h = ht[tid];
    h.assign((size_t)NP * BB, 0.0);
    std::vector<unsigned char> ct((size_t)CH * K);
#ifdef _OPENMP
    #pragma omp for schedule(dynamic, 1)
#endif
    for (int ch = 0; ch < nch; ch++) {
      const int a = ch * CH, b = std::min(N, a + CH), m = b - a;
      for (int i = 0; i < m; i++) for (int k = 0; k < K; k++) ct[(size_t)k * CH + i] = cc[(size_t)(a + i) * K + k];
      const double* mc = mu.data() + a;
      int pr = 0;
      for (int k = 0; k < K; k++) for (int l = 0; l <= k; l++, pr++) {
        double* blk = h.data() + (size_t)pr * BB;
        const unsigned char* ck = ct.data() + (size_t)k * CH;
        const unsigned char* cl = ct.data() + (size_t)l * CH;
        for (int i = 0; i < m; i++) blk[cl[i] * B1 + ck[i]] += mc[i];
      }
    }
  }
  std::vector<double> h((size_t)NP * BB, 0.0);
  // the team can be smaller than nt (OMP_THREAD_LIMIT, nested or dynamic teams): buffers of threads that never ran are empty
  for (int t = 0; t < nt; t++) {
    if (ht[t].size() != h.size()) continue;
    for (size_t j = 0; j < h.size(); j++) h[j] += ht[t][j];
  }
  NumericMatrix H(P, P);
  int pr = 0;
  for (int k = 0; k < K; k++) for (int l = 0; l <= k; l++, pr++) {
    const double* blk = h.data() + (size_t)pr * BB;
    for (int c2 = 1; c2 <= nf; c2++) for (int c1 = 1; c1 <= nf; c1++) {
      const double v = blk[c2 * B1 + c1];
      if (v == 0) continue;
      const int r = nf * k + c1 - 1, c = nf * l + c2 - 1;
      H(r, c) += v;
      if (k != l) H(c, r) += v;
    }
  }
  return List::create(_["gradient"] = grad, _["hessian_raw"] = H, _["xp"] = xp, _["score"] = score,
                      _["deviance"] = dev, _["null_deviance"] = dev0);
}

// Per offset and code (0..nf): number of positions and summed counts over the selected rows (feature support for
// codon_dwell(): codons without positions or reads at an offset are not estimated). y2 (optional, same length as y)
// gives a second summed count (used for the start values: expected counts under uniform density within gene).
// [[Rcpp::export]]
List codon_dwell_feature_counts_cpp(RawMatrix codes, IntegerVector rows, NumericVector y, int nf,
                                    Nullable<NumericVector> y2_ = R_NilValue, int threads = 1,
                                    Nullable<IntegerVector> cols_ = R_NilValue) {
  const std::vector<int> col = codon_dwell_cols(cols_, codes.ncol());
  const int N = rows.size(), K = col.size();
  const size_t NR = codes.nrow();
  if (y.size() != N) stop("codon_dwell_feature_counts_cpp: incompatible inputs");
  NumericVector y2v;
  const bool has2 = y2_.isNotNull();
  if (has2) { y2v = NumericVector(y2_); if (y2v.size() != N) stop("codon_dwell_feature_counts_cpp: incompatible y2"); }
  const unsigned char* cd = RAW(codes);
  const int* rw = INTEGER(rows);
  const double* yy = REAL(y);
  const double* y2 = has2 ? REAL(y2v) : nullptr;
  for (int i = 0; i < N; i++) if (rw[i] < 0 || (size_t)rw[i] >= NR)
    stop("codon_dwell_feature_counts_cpp: row index out of bounds");
  for (size_t j = 0; j < NR * (size_t)K; j++) if (cd[j] > nf)
    stop("codon_dwell_feature_counts_cpp: code larger than number of features");
  NumericMatrix n(nf + 1, K), ys(nf + 1, K), ys2(has2 ? nf + 1 : 0, has2 ? K : 0);
  double* np = REAL(n); double* yp = REAL(ys); double* y2p = has2 ? REAL(ys2) : nullptr;
#ifdef _OPENMP
  const int nt = std::max(1, std::min(threads, omp_get_num_procs()));
  #pragma omp parallel for num_threads(nt) schedule(dynamic, 1)
#endif
  for (int k = 0; k < K; k++) {
    const unsigned char* ck = cd + NR * col[k];
    double* nk = np + (size_t)(nf + 1) * k; double* yk = yp + (size_t)(nf + 1) * k;
    double* y2k = has2 ? y2p + (size_t)(nf + 1) * k : nullptr;
    for (int i = 0; i < N; i++) {
      const unsigned char c = ck[rw[i]];
      nk[c] += 1; yk[c] += yy[i];
      if (has2) y2k[c] += y2[i];
    }
  }
  return List::create(_["n"] = n, _["y"] = ys, _["y2"] = ys2);
}

// Weighted tabulation: out[bin[i]] += w[i] for bins 1..n (bins outside 1..n are ignored).
// [[Rcpp::export]]
NumericVector codon_dwell_tabulate_cpp(IntegerVector bin, NumericVector w, int n) {
  const R_xlen_t N = bin.size();
  if (w.size() != N) stop("codon_dwell_tabulate_cpp: incompatible inputs");
  NumericVector out(n);
  const int* b = INTEGER(bin); const double* ww = REAL(w); double* o = REAL(out);
  for (R_xlen_t i = 0; i < N; i++) { const int k = b[i]; if (k >= 1 && k <= n) o[k - 1] += ww[i]; }
  return out;
}

// P-site -> CDS lookup for codon_dwell_map(): per read (chromosome index into the read seqlevels, strand 1 "+",
// 2 "-", 3 "*" = both, position = start, or end on "-"), find the CDS exon containing it in every layer of
// non-overlapping exons (keys chromosome-strand id * 2^32 + position, sorted within layer; layer_end = cumulative
// layer sizes). A per layer and strand hint makes position-sorted reads mostly O(1). emit(read index 0-based,
// CDS index 1-based, 1-based position in the CDS) is called per hit, in read order.
template <class F>
static void codon_dwell_lookup(IntegerVector chr, IntegerVector strand, IntegerVector start, IntegerVector end,
                               IntegerVector lvmap, NumericVector key_start, NumericVector key_end,
                               IntegerVector layer_end, IntegerVector ex_start, IntegerVector ex_end,
                               LogicalVector ex_minus, IntegerVector ex_gene, IntegerVector ex_tx0, F emit) {
  const R_xlen_t n = chr.size();
  const int NL = layer_end.size();
  const double* ks = REAL(key_start); const double* ke = REAL(key_end);
  if (strand.size() != n || start.size() != n || end.size() != n) stop("codon_dwell_map_cpp: incompatible inputs");
  std::vector<int> hint(2 * NL, -1);
  for (R_xlen_t i = 0; i < n; i++) {
    const int c = chr[i];
    if (c == NA_INTEGER || c < 1 || c > lvmap.size()) continue;
    const int d = lvmap[c - 1];
    if (d == NA_INTEGER) continue;
    const int st = strand[i];
    const int pos = st == 2 ? end[i] : start[i];
    for (int s = 0; s < 2; s++) {
      if (st == 1 && s == 1) break;
      if (st == 2 && s == 0) continue;
      const double key = ((double)(d - 1) * 2 + s) * 4294967296.0 + pos;
      int a = 0;
      for (int l = 0; l < NL; l++) {
        const int b = layer_end[l];
        int& h = hint[2 * l + s];
        int j;
        if (h >= a && h < b && ks[h] <= key && (h + 1 == b || key < ks[h + 1])) {
          j = h;
        } else {
          const double* it = std::upper_bound(ks + a, ks + b, key);
          j = (int)(it - ks) - 1;
          if (j < a) { a = b; continue; }
          h = j;
        }
        if (key <= ke[j]) emit(i, ex_gene[j], ex_tx0[j] + (ex_minus[j] ? ex_end[j] - pos : pos - ex_start[j]) + 1);
        a = b;
      }
    }
  }
}

// Returns, per hit, the read index (1-based), CDS index (gene) and the 1-based position in the CDS (tx).
// [[Rcpp::export]]
List codon_dwell_map_cpp(IntegerVector chr, IntegerVector strand, IntegerVector start, IntegerVector end,
                         IntegerVector lvmap, NumericVector key_start, NumericVector key_end,
                         IntegerVector layer_end, IntegerVector ex_start, IntegerVector ex_end,
                         LogicalVector ex_minus, IntegerVector ex_gene, IntegerVector ex_tx0) {
  std::vector<int> qo, go, to;
  const R_xlen_t n = chr.size();
  qo.reserve(n); go.reserve(n); to.reserve(n);
  codon_dwell_lookup(chr, strand, start, end, lvmap, key_start, key_end, layer_end, ex_start, ex_end, ex_minus,
                     ex_gene, ex_tx0, [&](R_xlen_t i, int g, int t) {
                       qo.push_back((int)i + 1); go.push_back(g); to.push_back(t); });
  return List::create(_["idx"] = wrap(qo), _["gene"] = wrap(go), _["tx"] = wrap(to));
}

// Fused codon_dwell_map_cpp + codon_dwell_counts_cpp (no per-hit vectors): weights w per read; returns y (counts per
// design row, P-site codons inside the trimmed window) and gene_total (all codons and frames). Hits are summed in
// read order, so the result is identical to map + counts.
// [[Rcpp::export]]
List codon_dwell_map_count_cpp(IntegerVector chr, IntegerVector strand, IntegerVector start, IntegerVector end,
                               IntegerVector lvmap, NumericVector key_start, NumericVector key_end,
                               IntegerVector layer_end, IntegerVector ex_start, IntegerVector ex_end,
                               LogicalVector ex_minus, IntegerVector ex_gene, IntegerVector ex_tx0,
                               NumericVector w, IntegerVector ncodons, NumericVector row_start,
                               int trim_start, int trim_end, int nrow) {
  const int G = ncodons.size();
  if (w.size() != chr.size() || row_start.size() != G) stop("codon_dwell_map_count_cpp: incompatible inputs");
  NumericVector gt(G), y(nrow);
  const double* ww = REAL(w);
  codon_dwell_lookup(chr, strand, start, end, lvmap, key_start, key_end, layer_end, ex_start, ex_end, ex_minus,
                     ex_gene, ex_tx0, [&](R_xlen_t i, int gene, int t) {
                       const int g = gene - 1;
                       if (g < 0 || g >= G) stop("codon_dwell_map_count_cpp: gene index out of bounds");
                       gt[g] += ww[i];
                       const int cod = (t - 1) / 3 + 1;
                       if (cod > trim_start && cod <= ncodons[g] - trim_end) {
                         const R_xlen_t r = (R_xlen_t)row_start[g] + cod - trim_start - 1;
                         if (r < 0 || r >= nrow) stop("codon_dwell_map_count_cpp: row out of bounds");
                         y[r] += ww[i];
                       }
                     });
  return List::create(_["y"] = y, _["gene_total"] = gt);
}

// Counts of codon_dwell_counts(): gene_total[g] += w (all codons and frames), y[row] += wy for P-site codons inside
// the trimmed window (row = row_start[g] + codon - trim_start, 1-based).
// [[Rcpp::export]]
List codon_dwell_counts_cpp(IntegerVector gene, IntegerVector tx, NumericVector w, NumericVector wy,
                            IntegerVector ncodons, NumericVector row_start, int trim_start, int trim_end,
                            int nrow) {
  const R_xlen_t n = gene.size();
  const int G = ncodons.size();
  if (tx.size() != n || w.size() != n || wy.size() != n || row_start.size() != G)
    stop("codon_dwell_counts_cpp: incompatible inputs");
  NumericVector gt(G), y(nrow);
  for (R_xlen_t i = 0; i < n; i++) {
    const int g = gene[i] - 1;
    if (g < 0 || g >= G) stop("codon_dwell_counts_cpp: gene index out of bounds");
    gt[g] += w[i];
    const int cod = (tx[i] - 1) / 3 + 1;
    if (cod > trim_start && cod <= ncodons[g] - trim_end) {
      const R_xlen_t r = (R_xlen_t)row_start[g] + cod - trim_start - 1;
      if (r < 0 || r >= nrow) stop("codon_dwell_counts_cpp: row out of bounds");
      y[r] += wy[i];
    }
  }
  return List::create(_["y"] = y, _["gene_total"] = gt);
}

// ---------------------------------------------------------------------------------------------------------------
// Generalised term kernel of dwell_terms_model(): profiled-gene Poisson evaluation (as codon_dwell_eval_cpp) for a
// linear predictor built from "term columns" over a raw code matrix, plus an optional fixed offset per row.
//
// Term column t reads source column a_t (and optionally b_t) of codes and maps the code (pair) through a lookup
// table to a level: level = lut_t[code_a] or lut_t[code_a * ncode + code_b], 0..L_t (0 = no effect).
//  - one-hot column: parameter pstart_t + level - 1 for level > 0 (x = 1);
//  - amplitude column: one parameter pstart_t with covariate x = ampval_t[level] (x = 0 -> no effect).
// eta_i = offset_i + sum_t x_it * beta[param_it]. Pair terms (amino acid pairs), amino acid / codon main effects,
// motif indicators, state / position terms and per-library amplitudes on consensus shapes are all term columns.
// The Hessian is accumulated per pair of term columns into (L_t + 1) x (L_u + 1) slot blocks (amplitude columns
// have one slot) per chunk of positions; levels are recomputed per chunk (no N x T level matrix is stored).
// Returns gradient, hessian_raw, xp, score, deviance, null_deviance as codon_dwell_eval_cpp.
struct DwellTerms {
  int T, ncode;
  std::vector<int> a, b, L, pstart;
  std::vector<char> amp;
  std::vector<const int*> lut;
  std::vector<const double*> ampval;
  std::vector<int> slots; // L_t + 1 (one-hot) or 2 (amplitude)
};

static DwellTerms dwell_terms_spec(List spec, int ncode, int ncol, int P) {
  DwellTerms d;
  IntegerVector a = spec["a"], b = spec["b"], L = spec["L"], ps = spec["pstart"];
  LogicalVector amp = spec["amp"];
  List lut = spec["lut"], av = spec["ampval"];
  d.T = a.size(); d.ncode = ncode;
  if (d.T < 1) stop("dwell_terms: no term columns");
  for (int t = 0; t < d.T; t++) {
    if (a[t] < 0 || a[t] >= ncol || b[t] >= ncol) stop("dwell_terms: source column out of bounds");
    IntegerVector lt = lut[t];
    const int need = b[t] >= 0 ? ncode * ncode : ncode;
    if (lt.size() != need) stop("dwell_terms: lookup table of wrong size");
    for (int j = 0; j < need; j++) if (lt[j] < 0 || lt[j] > L[t]) stop("dwell_terms: lookup level out of range");
    d.a.push_back(a[t]); d.b.push_back(b[t]); d.L.push_back(L[t]); d.pstart.push_back(ps[t]);
    d.amp.push_back(amp[t]); d.lut.push_back(INTEGER(lt));
    if (amp[t]) {
      NumericVector v = av[t];
      if (v.size() != L[t] + 1) stop("dwell_terms: amplitude values of wrong size");
      d.ampval.push_back(REAL(v));
      if (ps[t] < 0 || ps[t] >= P) stop("dwell_terms: parameter index out of bounds");
      d.slots.push_back(2);
    } else {
      d.ampval.push_back(nullptr);
      if (ps[t] < 0 || ps[t] + L[t] > P) stop("dwell_terms: parameter index out of bounds");
      d.slots.push_back(L[t] + 1);
    }
  }
  return d;
}

// level and x of term t at design row r
static inline void dwell_term_at(const DwellTerms& d, const unsigned char* cd, size_t NR, size_t r, int t,
                                 int& slot, double& x) {
  const int ca = cd[r + NR * d.a[t]];
  const int lev = d.b[t] >= 0 ? d.lut[t][ca * d.ncode + cd[r + NR * d.b[t]]] : d.lut[t][ca];
  if (d.amp[t]) { x = d.ampval[t][lev]; slot = x != 0 ? 1 : 0; }
  else { slot = lev; x = lev > 0 ? 1.0 : 0.0; }
}

// [[Rcpp::export]]
List dwell_terms_eval_cpp(RawMatrix codes, IntegerVector rows, NumericVector y, IntegerVector starts,
                          NumericVector beta, List spec, int ncode, NumericVector offset,
                          bool hessian = true, bool scores = false, int threads = 1) {
  const int N = rows.size(), G = starts.size() - 1, P = beta.size();
  const size_t NR = codes.nrow();
  const DwellTerms d = dwell_terms_spec(spec, ncode, codes.ncol(), P);
  const int T = d.T;
  if (y.size() != N || G < 1 || starts[G] != N) stop("dwell_terms_eval_cpp: incompatible inputs");
  const bool has_off = offset.size() > 0;
  if (has_off && offset.size() != N) stop("dwell_terms_eval_cpp: offset must have one value per row");
  const unsigned char* cd = RAW(codes);
  const int* rw = INTEGER(rows);
  const double* yy = REAL(y);
  const double* bb = REAL(beta);
  const double* of = has_off ? REAL(offset) : nullptr;
  for (int i = 0; i < N; i++) if (rw[i] < 0 || (size_t)rw[i] >= NR) stop("dwell_terms_eval_cpp: row out of bounds");
  // codes < ncode is validated once per design on the R side (udm_extend_design / udm_eval), not per evaluation
  for (int g = 0; g < G; g++) if (starts[g + 1] < starts[g]) stop("dwell_terms_eval_cpp: starts must be increasing");
#ifdef _OPENMP
  const int nt = std::max(1, std::min(threads, omp_get_num_procs()));
#else
  const int nt = 1;
#endif
  std::vector<double> mu(N);
  NumericMatrix xp(hessian ? P : 0, hessian ? G : 0);
  NumericMatrix score(scores ? P : 0, scores ? G : 0);
  double* xp_ptr = hessian ? REAL(xp) : nullptr;
  double* score_ptr = scores ? REAL(score) : nullptr;
  std::vector<std::vector<double>> grt(nt, std::vector<double>(P, 0.0));
  std::vector<std::vector<double>> sgt(nt, std::vector<double>(P, 0.0));
  double dev = 0, dev0 = 0;
#ifdef _OPENMP
  #pragma omp parallel for num_threads(nt) schedule(dynamic, 8) reduction(+:dev,dev0)
#endif
  for (int g = 0; g < G; g++) {
#ifdef _OPENMP
    const int tid = omp_get_thread_num();
#else
    const int tid = 0;
#endif
    const int a = starts[g], b = starts[g + 1], m = b - a;
    if (m <= 0) continue;
    double n = 0, mx = -INFINITY;
    std::vector<double> ex(m);
    std::vector<int> sl((size_t)m * T); std::vector<double> xx((size_t)m * T);
    for (int i = a; i < b; i++) {
      double v = has_off ? of[i] : 0; n += yy[i];
      const size_t r = rw[i];
      for (int t = 0; t < T; t++) {
        int s; double x;
        dwell_term_at(d, cd, NR, r, t, s, x);
        sl[(size_t)(i - a) * T + t] = s; xx[(size_t)(i - a) * T + t] = x;
        if (s) v += x * bb[d.pstart[t] + (d.amp[t] ? 0 : s - 1)];
      }
      ex[i - a] = v; mx = std::max(mx, v);
    }
    double z = 0;
    for (int j = 0; j < m; j++) { ex[j] = std::exp(ex[j] - mx); z += ex[j]; }
    double* xg = hessian ? xp_ptr + (size_t)g * P : nullptr;
    double* sg = scores ? score_ptr + (size_t)g * P : sgt[tid].data();
    if (!scores) std::fill(sgt[tid].begin(), sgt[tid].end(), 0.0);
    for (int i = a; i < b; i++) {
      const double p = ex[i - a] / z, yi = yy[i];
      mu[i] = n * p;
      if (yi > 0) {
        dev += 2 * yi * (std::log(yi / n) - std::log(p));
        dev0 += 2 * yi * std::log(yi * m / n);
      }
      const double s = yi - mu[i];
      for (int t = 0; t < T; t++) {
        const int sv = sl[(size_t)(i - a) * T + t];
        if (sv) {
          const double x = xx[(size_t)(i - a) * T + t];
          const int id = d.pstart[t] + (d.amp[t] ? 0 : sv - 1);
          if (hessian) xg[id] += p * x;
          sg[id] += s * x;
        }
      }
    }
    double* gr = grt[tid].data();
    for (int j = 0; j < P; j++) gr[j] += sg[j];
    if (hessian) { const double sn = std::sqrt(n); for (int j = 0; j < P; j++) xg[j] *= sn; }
  }
  NumericVector grad(P);
  for (int t = 0; t < nt; t++) for (int j = 0; j < P; j++) grad[j] += grt[t][j];
  if (!hessian) {
    return List::create(_["gradient"] = grad, _["score"] = score,
                        _["deviance"] = dev, _["null_deviance"] = dev0);
  }
  // slot blocks per term pair (t >= u)
  std::vector<size_t> boff; size_t tot = 0;
  for (int t = 0; t < T; t++) for (int u = 0; u <= t; u++) { boff.push_back(tot); tot += (size_t)d.slots[t] * d.slots[u]; }
  const int CH = 8192;
  const int nch = (N + CH - 1) / CH;
  std::vector<std::vector<double>> ht(nt);
#ifdef _OPENMP
  #pragma omp parallel num_threads(nt)
#endif
  {
#ifdef _OPENMP
    const int tid = omp_get_thread_num();
#else
    const int tid = 0;
#endif
    std::vector<double>& h = ht[tid];
    h.assign(tot, 0.0);
    std::vector<int> st((size_t)CH * T);
    std::vector<double> sx((size_t)CH * T);
#ifdef _OPENMP
    #pragma omp for schedule(dynamic, 1)
#endif
    for (int ch = 0; ch < nch; ch++) {
      const int a = ch * CH, b = std::min(N, a + CH), m = b - a;
      for (int i = 0; i < m; i++) for (int t = 0; t < T; t++) {
        int s; double x;
        dwell_term_at(d, cd, NR, rw[a + i], t, s, x);
        st[(size_t)t * CH + i] = s; sx[(size_t)t * CH + i] = x * (s ? 1.0 : 0.0);
      }
      const double* mc = mu.data() + a;
      int pr = 0;
      for (int t = 0; t < T; t++) for (int u = 0; u <= t; u++, pr++) {
        double* blk = h.data() + boff[pr];
        const int Bt = d.slots[t];
        const int* stt = st.data() + (size_t)t * CH; const int* stu = st.data() + (size_t)u * CH;
        const double* sxt = sx.data() + (size_t)t * CH; const double* sxu = sx.data() + (size_t)u * CH;
        if (!d.amp[t] && !d.amp[u]) {
          for (int i = 0; i < m; i++) blk[stu[i] * Bt + stt[i]] += mc[i];
        } else {
          for (int i = 0; i < m; i++) blk[stu[i] * Bt + stt[i]] += mc[i] * sxt[i] * sxu[i];
        }
      }
    }
  }
  std::vector<double> h(tot, 0.0);
  for (int t = 0; t < nt; t++) {
    if (ht[t].size() != h.size()) continue;
    for (size_t j = 0; j < h.size(); j++) h[j] += ht[t][j];
  }
  NumericMatrix H(P, P);
  int pr = 0;
  for (int t = 0; t < T; t++) for (int u = 0; u <= t; u++, pr++) {
    const double* blk = h.data() + boff[pr];
    const int Bt = d.slots[t], Bu = d.slots[u];
    for (int su = 1; su < Bu; su++) for (int s1 = 1; s1 < Bt; s1++) {
      const double v = blk[su * Bt + s1];
      if (v == 0) continue;
      const int r = d.pstart[t] + (d.amp[t] ? 0 : s1 - 1), c = d.pstart[u] + (d.amp[u] ? 0 : su - 1);
      H(r, c) += v;
      if (t != u) H(c, r) += v;
    }
  }
  return List::create(_["gradient"] = grad, _["hessian_raw"] = H, _["xp"] = xp, _["score"] = score,
                      _["deviance"] = dev, _["null_deviance"] = dev0);
}

// Per term column: positions and summed y per level over the selected rows (feature support / centring weights).
// [[Rcpp::export]]
List dwell_terms_level_counts_cpp(RawMatrix codes, IntegerVector rows, NumericVector y, List spec, int ncode,
                                  int P) {
  const int N = rows.size();
  const size_t NR = codes.nrow();
  const DwellTerms d = dwell_terms_spec(spec, ncode, codes.ncol(), P);
  const unsigned char* cd = RAW(codes);
  const int* rw = INTEGER(rows);
  List nl(d.T), yl(d.T);
  for (int t = 0; t < d.T; t++) {
    NumericVector n(d.L[t] + 1), ys(d.L[t] + 1);
    const int* lt = d.lut[t];
    const int ca = d.a[t], cb = d.b[t];
    for (int i = 0; i < N; i++) {
      const size_t r = rw[i];
      const int c1 = cd[r + NR * ca];
      if (c1 >= ncode) stop("dwell_terms_level_counts_cpp: code >= ncode");
      int lev;
      if (cb >= 0) {
        const int c2 = cd[r + NR * cb];
        if (c2 >= ncode) stop("dwell_terms_level_counts_cpp: code >= ncode");
        lev = lt[c1 * ncode + c2];
      } else lev = lt[c1];
      n[lev] += 1; ys[lev] += y[i];
    }
    nl[t] = n; yl[t] = ys;
  }
  return List::create(_["n"] = nl, _["y"] = yl);
}

// Elongation contributions of dwell_terms per codon row (dwell_terms_eta / state fit): rows grouped by ORF with consecutive
// codon numbers. sidx: sense codon index 1..S (0 = not a sense codon of the ORF: stop / leader), orf: 1-based ORF per row,
// cnum: P-site codon number, n: codons per ORF incl. the stop. The codon at offset o of row r is the ORF's codon
// cnum + 1 + o if 1 <= that <= n - 1. main_off / main_val: per offset a vector of S values (aa + syn); pair_o1/o2, pair_M
// (A x A, column-major), aai: amino acid index 1..A per sense codon; motifs: list of (type 0 = all offsets in set,
// 1 = count of set members over offsets -> value per count 0..), offsets, set (logical per sense codon), values.
// [[Rcpp::export]]
List dwell_eta_rows_cpp(IntegerVector sidx, IntegerVector orf, IntegerVector cnum, IntegerVector n,
                        IntegerVector main_off, List main_val, IntegerVector pair_o1, IntegerVector pair_o2,
                        List pair_M, IntegerVector aai, int A, List motifs) {
  const R_xlen_t N = sidx.size();
  if (orf.size() != N || cnum.size() != N) stop("dwell_eta_rows_cpp: incompatible inputs");
  const int G = n.size();
  std::vector<R_xlen_t> first(G + 1, -1);
  for (R_xlen_t i = 0; i < N; i++) { const int g = orf[i] - 1; if (g < 0 || g >= G) stop("orf out of range"); if (first[g] < 0) first[g] = i; }
  NumericVector dm(N), dp(N), dmo(N);
  const int S = aai.size();
  auto cod = [&](R_xlen_t i, int o) -> int {
    const int g = orf[i] - 1; const int t = cnum[i] + 1 + o;
    if (t < 1 || t > n[g] - 1) return 0;
    const R_xlen_t r = first[g] + (t - cnum[first[g]]);
    if (r < 0 || r >= N || orf[r] != orf[i]) return 0;
    const int c = sidx[r];
    return (c >= 1 && c <= S) ? c : 0;
  };
  std::vector<const double*> mv; for (int k = 0; k < main_off.size(); k++) { NumericVector v = main_val[k]; if (v.size() != S) stop("main values"); mv.push_back(REAL(v)); }
  std::vector<const double*> pm; for (int k = 0; k < pair_o1.size(); k++) { NumericVector v = pair_M[k]; if (v.size() != A * A) stop("pair matrix"); pm.push_back(REAL(v)); }
  for (R_xlen_t i = 0; i < N; i++) {
    double a = 0;
    for (int k = 0; k < main_off.size(); k++) { const int c = cod(i, main_off[k]); if (c) a += mv[k][c - 1]; }
    dm[i] = a;
    double b = 0;
    for (int k = 0; k < pair_o1.size(); k++) {
      const int c1 = cod(i, pair_o1[k]); if (!c1) continue; const int c2 = cod(i, pair_o2[k]); if (!c2) continue;
      b += pm[k][(aai[c1 - 1] - 1) + A * (aai[c2 - 1] - 1)];
    }
    dp[i] = b;
  }
  for (int m = 0; m < motifs.size(); m++) {
    List mo = motifs[m];
    const int type = as<int>(mo["type"]);
    IntegerVector off = mo["offsets"]; LogicalVector set = mo["set"]; NumericVector val = mo["values"];
    for (R_xlen_t i = 0; i < N; i++) {
      if (type == 0) {
        bool all = true;
        for (int k = 0; k < off.size() && all; k++) { const int c = cod(i, off[k]); all = c && set[c - 1]; }
        if (all) dmo[i] += val[0];
      } else {
        int cnt = 0;
        for (int k = 0; k < off.size(); k++) { const int c = cod(i, off[k]); if (c && set[c - 1]) cnt++; }
        if (cnt < val.size()) dmo[i] += val[cnt]; else dmo[i] += val[val.size() - 1];
      }
    }
  }
  return List::create(_["main"] = dm, _["pair"] = dp, _["motif"] = dmo);
}
