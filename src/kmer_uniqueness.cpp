#include <Rcpp.h>
#include <algorithm>
#include <cstdint>
#include <string>
#include <vector>

// k-mer uniqueness of a (simulated) genome for the opt-in mappability layer (mappability_options()).
// Every k-mer of every sequence is counted on both strands (2-bit code, k <= 32), so the count of a read's
// sequence is the number of places an exact aligner could put it, on either strand.

namespace {

inline int base_code(char c) {
  switch (c) {
  case 'A': case 'a': return 0;
  case 'C': case 'c': return 1;
  case 'G': case 'g': return 2;
  case 'T': case 't': return 3;
  default: return -1;
  }
}

// Forward and reverse-complement codes of seq[start, start + k), false when it holds a non-ACGT base.
inline bool kmer_codes(const std::string& seq, std::size_t start, int k, uint64_t& fwd, uint64_t& rev) {
  fwd = 0; rev = 0;
  for (int j = 0; j < k; ++j) {
    const int b = base_code(seq[start + j]);
    if (b < 0) return false;
    fwd = (fwd << 2) | static_cast<uint64_t>(b);
    rev |= static_cast<uint64_t>(3 - b) << (2 * j);
  }
  return true;
}

}  // namespace

// Count, for each query, how often its k-mer occurs in `seqs` on either strand.
// query_seq: 1-based index into seqs; query_start: 1-based leftmost genomic position of the read;
// query_minus: TRUE when the read lies on the minus strand (its sequence is the reverse complement).
// Returns 0 for queries outside the sequence or with a non-ACGT base (not mappable).
// [[Rcpp::export]]
Rcpp::IntegerVector kmer_occurrences_cpp(Rcpp::CharacterVector seqs, int k,
                                         Rcpp::IntegerVector query_seq,
                                         Rcpp::IntegerVector query_start,
                                         Rcpp::LogicalVector query_minus) {
  if (k < 1 || k > 32) Rcpp::stop("k must be between 1 and 32");
  std::vector<std::string> s(seqs.size());
  std::size_t total = 0;
  for (R_xlen_t i = 0; i < seqs.size(); ++i) {
    s[i] = Rcpp::as<std::string>(seqs[i]);
    if (s[i].size() >= static_cast<std::size_t>(k)) total += s[i].size() - k + 1;
  }
  std::vector<uint64_t> codes;
  codes.reserve(2 * total);
  for (const std::string& seq : s) {
    if (seq.size() < static_cast<std::size_t>(k)) continue;
    for (std::size_t p = 0; p + k <= seq.size(); ++p) {
      uint64_t f, r;
      if (!kmer_codes(seq, p, k, f, r)) continue;
      codes.push_back(f);
      if (r != f) codes.push_back(r);  // palindromic k-mer (even k): one locus, count it once
    }
  }
  std::sort(codes.begin(), codes.end());
  const R_xlen_t n = query_start.size();
  Rcpp::IntegerVector out(n);
  for (R_xlen_t i = 0; i < n; ++i) {
    const int si = query_seq[i];
    const int st = query_start[i];
    if (si == NA_INTEGER || st == NA_INTEGER || si < 1 || si > static_cast<int>(s.size()) || st < 1) {
      out[i] = 0; continue;
    }
    const std::string& seq = s[si - 1];
    const std::size_t p = static_cast<std::size_t>(st - 1);
    if (p + k > seq.size()) { out[i] = 0; continue; }
    uint64_t f, r;
    if (!kmer_codes(seq, p, k, f, r)) { out[i] = 0; continue; }
    const uint64_t key = query_minus[i] == TRUE ? r : f;
    const auto range = std::equal_range(codes.begin(), codes.end(), key);
    out[i] = static_cast<int>(range.second - range.first);
  }
  return out;
}
