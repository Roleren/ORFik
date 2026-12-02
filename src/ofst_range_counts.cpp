// Read counts of transcripts (exon groups) from aligned reads (GAlignments), one sweep per library.
//
// Same numbers as countOverlaps / countOverlapsW(<GRangesList>, <GAlignments>): a read counts
// once for a transcript when any of its reference blocks (CIGAR M, =, X and D; N splits blocks)
// overlaps any exon of the transcript by at least one base, on a compatible strand ("*" matches
// both strands; ignore_strand matches all). Weighted: the read adds its weight instead of 1.
//
// Per chromosome and strand the exon borders cut the genome into elementary segments; each
// segment lists the transcripts covering it (CSR arrays). A read block visits the segments it
// overlaps (binary search for the first), and each transcript of those segments gets the read once
// (last_read[tx] marks the read that counted it last). The exons of all regions of a count table
// (mrna, leaders, cds, trailers) are one index, so every library is read once for all of them.
#include <Rcpp.h>
#include <algorithm>
#include <unordered_map>
#include <vector>

namespace {

struct SegIndex {
  std::vector<int> bnd;      // sorted unique borders: exon starts and ends + 1
  std::vector<int> off;      // CSR offsets into tx, one per segment + 1 (segment k = [bnd[k], bnd[k+1] - 1])
  std::vector<int> tx;       // transcript ids per segment
};

void build_index(SegIndex& ix, const std::vector<int>& es, const std::vector<int>& ee, const std::vector<int>& et) {
  const size_t n = es.size();
  ix.bnd.clear(); ix.bnd.reserve(2 * n);
  for (size_t i = 0; i < n; ++i) { ix.bnd.push_back(es[i]); ix.bnd.push_back(ee[i] + 1); }
  std::sort(ix.bnd.begin(), ix.bnd.end());
  ix.bnd.erase(std::unique(ix.bnd.begin(), ix.bnd.end()), ix.bnd.end());
  const size_t nseg = ix.bnd.empty() ? 0 : ix.bnd.size() - 1;
  std::vector<int> cnt(nseg + 1, 0);
  std::vector<int> first(n), last(n);
  for (size_t i = 0; i < n; ++i) {
    first[i] = std::lower_bound(ix.bnd.begin(), ix.bnd.end(), es[i]) - ix.bnd.begin();
    last[i] = std::lower_bound(ix.bnd.begin(), ix.bnd.end(), ee[i] + 1) - ix.bnd.begin();  // exclusive
    for (int k = first[i]; k < last[i]; ++k) ++cnt[k];
  }
  ix.off.assign(nseg + 1, 0);
  for (size_t k = 0; k < nseg; ++k) ix.off[k + 1] = ix.off[k] + cnt[k];
  ix.tx.assign(ix.off[nseg], 0);
  std::vector<int> pos(ix.off.begin(), ix.off.end() - (nseg ? 1 : 0));
  for (size_t i = 0; i < n; ++i)
    for (int k = first[i]; k < last[i]; ++k) ix.tx[pos[k]++] = et[i];
}

// Reference blocks of a CIGAR string, as offsets from the alignment start (0-based, inclusive).
// Returns false for a CIGAR without reference bases or with an unknown operation.
bool cigar_blocks(const char* c, std::vector<std::pair<int, int> >& out) {
  out.clear();
  long ref = 0, bstart = -1, num = 0;
  bool any = false;
  for (const char* p = c; *p; ++p) {
    const char ch = *p;
    if (ch >= '0' && ch <= '9') { num = num * 10 + (ch - '0'); continue; }
    switch (ch) {
      case 'M': case '=': case 'X': case 'D':
        if (num > 0) { if (bstart < 0) bstart = ref; ref += num; any = true; }
        break;
      case 'N':
        if (bstart >= 0) { out.emplace_back(bstart, ref - 1); bstart = -1; }
        ref += num;
        break;
      case 'I': case 'S': case 'H': case 'P':
        break;
      default:
        return false;
    }
    num = 0;
  }
  if (bstart >= 0) out.emplace_back(bstart, ref - 1);
  return any && !out.empty();
}

// expand run-length (values, lengths) lazily: value at element i, i increasing
struct RunCursor {
  const int* v; const int* l; R_xlen_t nrun, run = 0; double end;
  RunCursor(const Rcpp::IntegerVector& values, const Rcpp::IntegerVector& lengths)
    : v(values.begin()), l(lengths.begin()), nrun(values.size()), end(nrun ? lengths[0] : 0) {}
  int at(R_xlen_t i) {
    while (i >= end && run + 1 < nrun) { ++run; end += l[run]; }
    return v[run];
  }
};

}  // namespace

// ex_*: exons (chromosome code 1..n_chr or NA = never overlapped, strand code 1 "+", 2 "-", 3 "*",
// start, end, transcript id 0..n_tx-1). rd_*: reads; chromosome and strand as runs (Rle values and
// lengths, codes as for exons), start, CIGAR strings, weight (NULL = 1 per read, or numeric of the
// read count). Returns a double vector of n_tx counts, or NULL when a CIGAR has no reference block.
// [[Rcpp::export]]
SEXP ofst_range_counts_cpp(Rcpp::IntegerVector ex_chr, Rcpp::IntegerVector ex_strand,
                           Rcpp::IntegerVector ex_start, Rcpp::IntegerVector ex_end,
                           Rcpp::IntegerVector ex_tx, int n_tx, int n_chr,
                           Rcpp::IntegerVector rd_chr_values, Rcpp::IntegerVector rd_chr_lengths,
                           Rcpp::IntegerVector rd_strand_values, Rcpp::IntegerVector rd_strand_lengths,
                           Rcpp::IntegerVector rd_start, Rcpp::CharacterVector rd_cigar,
                           SEXP weight, bool ignore_strand) {
  const R_xlen_t n_ex = ex_chr.size(), n_rd = rd_start.size();
  if (rd_cigar.size() != n_rd) Rcpp::stop("cigar and start must have equal length");
  const bool has_w = !Rf_isNull(weight);
  if (has_w && XLENGTH(weight) != n_rd) Rcpp::stop("weight must have one value per read");
  const bool w_int = has_w && TYPEOF(weight) == INTSXP;
  if (has_w && !w_int && TYPEOF(weight) != REALSXP) Rcpp::stop("weight must be integer or double");
  const int* wi = w_int ? INTEGER(weight) : nullptr;
  const double* wd = (has_w && !w_int) ? REAL(weight) : nullptr;

  // index groups: ignore_strand -> one per chromosome (key chr); else key 2 * chr + (0 "+", 1 "-");
  // "*" exons go to both strand groups
  const int n_grp = ignore_strand ? n_chr + 1 : 2 * (n_chr + 1);
  std::vector<std::vector<int> > gs(n_grp), ge(n_grp), gt(n_grp);
  for (R_xlen_t i = 0; i < n_ex; ++i) {
    const int c = ex_chr[i];
    if (c == NA_INTEGER || c < 1 || c > n_chr) continue;
    const int s = ex_start[i], e = ex_end[i], t = ex_tx[i], st = ex_strand[i];
    if (t < 0 || t >= n_tx) Rcpp::stop("transcript id out of range");
    if (ignore_strand) { gs[c].push_back(s); ge[c].push_back(e); gt[c].push_back(t); continue; }
    if (st == 1 || st == 3) { gs[2 * c].push_back(s); ge[2 * c].push_back(e); gt[2 * c].push_back(t); }
    if (st == 2 || st == 3) { gs[2 * c + 1].push_back(s); ge[2 * c + 1].push_back(e); gt[2 * c + 1].push_back(t); }
  }
  std::vector<SegIndex> ix(n_grp);
  for (int g = 0; g < n_grp; ++g) if (!gs[g].empty()) build_index(ix[g], gs[g], ge[g], gt[g]);
  gs.clear(); ge.clear(); gt.clear();

  // CIGAR blocks per distinct string (CHARSXPs are cached, so the pointer identifies the string)
  std::unordered_map<SEXP, int> cig_id;
  std::vector<std::vector<std::pair<int, int> > > cig_blocks;
  std::vector<std::pair<int, int> > tmp;

  std::vector<double> counts(n_tx, 0.0);
  std::vector<R_xlen_t> last_read(n_tx, -1);
  RunCursor chr_cur(rd_chr_values, rd_chr_lengths), str_cur(rd_strand_values, rd_strand_lengths);
  SEXP cig_sexp = rd_cigar;
  for (R_xlen_t r = 0; r < n_rd; ++r) {
    const int c = chr_cur.at(r), st = str_cur.at(r);
    if (c == NA_INTEGER || c < 1 || c > n_chr) continue;
    SEXP cs = STRING_ELT(cig_sexp, r);
    auto it = cig_id.find(cs);
    int id;
    if (it == cig_id.end()) {
      if (cs == NA_STRING || !cigar_blocks(CHAR(cs), tmp)) return R_NilValue;
      id = cig_blocks.size(); cig_blocks.push_back(tmp); cig_id.emplace(cs, id);
    } else id = it->second;
    const std::vector<std::pair<int, int> >& blocks = cig_blocks[id];
    const double w = has_w ? (w_int ? static_cast<double>(wi[r]) : wd[r]) : 1.0;
    const int s0 = rd_start[r];
    int g_list[2]; int n_g = 0;
    if (ignore_strand) g_list[n_g++] = c;
    else {
      if (st == 1 || st == 3) g_list[n_g++] = 2 * c;
      if (st == 2 || st == 3) g_list[n_g++] = 2 * c + 1;
    }
    for (int gi = 0; gi < n_g; ++gi) {
      const SegIndex& x = ix[g_list[gi]];
      if (x.bnd.size() < 2) continue;
      const int nseg = x.bnd.size() - 1;
      for (const auto& b : blocks) {
        const int bs = s0 + b.first, be = s0 + b.second;
        int k = std::upper_bound(x.bnd.begin(), x.bnd.end(), bs) - x.bnd.begin() - 1;
        if (k < 0) k = 0;
        for (; k < nseg && x.bnd[k] <= be; ++k) {
          for (int j = x.off[k]; j < x.off[k + 1]; ++j) {
            const int t = x.tx[j];
            if (last_read[t] != r) { last_read[t] = r; counts[t] += w; }
          }
        }
      }
    }
  }
  return Rcpp::wrap(counts);
}
