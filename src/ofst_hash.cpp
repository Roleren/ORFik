#include <Rcpp.h>
#include <cstdint>

// splitmix64 finalizer of (chromosome hash, coordinate) -> [0, 2^32) as double. The chromosome hash is
// computed in R per chromosome NAME (independent of factor coding), so the result depends only on the
// (chromosome, coordinate) pair: used to partition OFST merge leaves on the strand-aware 5' end.
static inline uint64_t ofst_mix64(uint64_t z) {
  z += 0x9E3779B97F4A7C15ULL;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

// [[Rcpp::export]]
Rcpp::NumericVector ofst_site_hash_cpp(Rcpp::IntegerVector code, Rcpp::NumericVector chr_hash,
                                       Rcpp::IntegerVector site) {
  const R_xlen_t n = code.size();
  if (site.size() != n) Rcpp::stop("code and site lengths differ");
  const R_xlen_t nchr = chr_hash.size();
  Rcpp::NumericVector out(n);
  const int* c = code.begin(); const int* s = site.begin(); const double* ch = chr_hash.begin();
  double* o = out.begin();
  for (R_xlen_t i = 0; i < n; ++i) {
    if (c[i] == NA_INTEGER || c[i] < 1 || c[i] > nchr || s[i] == NA_INTEGER) Rcpp::stop("invalid chromosome code or coordinate");
    const uint64_t key = (static_cast<uint64_t>(static_cast<uint32_t>(ch[c[i] - 1])) << 32) ^
                         static_cast<uint64_t>(static_cast<uint32_t>(s[i]));
    o[i] = static_cast<double>(ofst_mix64(key) >> 32);
  }
  return out;
}

// Partition bucket floor(hash / 2^depth) mod bins of ofst_site_hash_cpp, as integer (no double %% in R).
// [[Rcpp::export]]
Rcpp::IntegerVector ofst_site_bucket_cpp(Rcpp::IntegerVector code, Rcpp::NumericVector chr_hash,
                                         Rcpp::IntegerVector site, int depth, double bins) {
  Rcpp::NumericVector h = ofst_site_hash_cpp(code, chr_hash, site);
  const R_xlen_t n = h.size();
  Rcpp::IntegerVector out(n);
  if (depth < 0 || depth > 32 || bins < 1 || bins > 4294967296.0) Rcpp::stop("invalid depth or bins");
  const uint64_t b = static_cast<uint64_t>(bins);
  for (R_xlen_t i = 0; i < n; ++i)
    out[i] = static_cast<int>((static_cast<uint64_t>(h[i]) >> depth) % b);
  return out;
}
