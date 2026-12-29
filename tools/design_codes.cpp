// Searches for good column degrees. For each number of layers it prints the shapes that correct the
// highest error rate, and the efficiency f = syndrome bits / (frame * h(p)). f = 1 is the Shannon limit.
// Usage: design_codes <layers> [candidates] [frames]
//        design_codes limits <first layer> <last layer> <step>   (writes rows for src/ldpc_limits.inc)
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <random>
#include <string>

#include "qkd/ldpc.hpp"

using namespace qkd;

double h2(double p) { return -p * std::log2(p) - (1 - p) * std::log2(1 - p); }
double inverse_h2(double y) {
  double lo = 1e-9, hi = 0.5;
  for (int i = 0; i < 60; ++i) (h2((lo + hi) / 2) < y ? lo : hi) = (lo + hi) / 2;
  return lo;
}

bool works(const Code& c, double p, int frames, int allowed) {
  std::mt19937_64 rng(42);
  std::bernoulli_distribution flip(p);
  int bad = 0;
  for (int f = 0; f < frames; ++f) {
    std::vector<u64> zero(kFrame / 64), bits(kFrame / 64);
    for (int i = 0; i < kFrame; ++i) bits[i / 64] |= u64(flip(rng)) << (i % 64);
    const auto syn = syndrome(c, zero.data());
    bad += !(decode(c, syn.data(), bits.data(), p).ok && bits == zero);
    if (bad > allowed) return false;
  }
  return true;
}

int main(int argc, char** argv) {
  if (argc < 2) return 2;
  if (std::string(argv[1]) == "limits" && argc == 5) {
    // Highest error rate at which all of 24 frames decode.
    for (int l = std::atoi(argv[2]); l <= std::atoi(argv[3]); l += std::atoi(argv[4])) {
      const Code c = make_code(l);
      double lo = 0, hi = inverse_h2(double(l) / kColumns);
      for (int i = 0; i < 8; ++i) (works(c, i == 0 ? hi * 0.75 : (lo + hi) / 2, 24, 0) ? lo : hi) = i == 0 ? hi * 0.75 : (lo + hi) / 2;
      std::printf("%d %.5f %.3f\n", l, lo, double(l) / kColumns / h2(std::max(lo, 1e-9)));
      std::fflush(stdout);
    }
    return 0;
  }
  const int layers = std::atoi(argv[1]), candidates = argc > 2 ? std::atoi(argv[2]) : 40;
  const int frames = argc > 3 ? std::atoi(argv[3]) : 4;
  const double target = double(layers) / kColumns, shannon = inverse_h2(target);
  std::mt19937_64 rng(7);
  struct Row { double f, p; CodeShape s; int scale; };
  std::vector<Row> rows;
  double best = 0;
  for (int k = 0; k < candidates; ++k) {
    CodeShape s;
    int scale = 11 + int(rng() % 4);
    if (k == 0) {
      s = default_shape(layers);
    } else {
      s.degree2 = std::max(1, int(layers * (0.5 + 0.5 * double(rng() % 1000) / 1000)) - 1);
      s.high = int(kColumns * (0.05 + 0.4 * double(rng() % 1000) / 1000));
      s.high_degree = std::min(layers, 5 + int(rng() % 12));
    }
    Code c = make_code(layers, s);
    if (k == 0) scale = c.scale16;
    c.scale16 = scale;
    double p = std::max(best * 0.99, shannon * 0.6);  // skip shapes that lose to the best one
    if (k == 0) p = shannon * 0.6;
    if (!works(c, p, frames, 0)) continue;
    double lo = p, hi = shannon;
    for (int i = 0; i < 6; ++i) (works(c, (lo + hi) / 2, frames, 0) ? lo : hi) = (lo + hi) / 2;
    best = std::max(best, lo);
    rows.push_back({target / h2(lo), lo, s, scale});
  }
  std::sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) { return a.f < b.f; });
  for (std::size_t i = 0; i < std::min<std::size_t>(rows.size(), 4); ++i) {
    const Row& r = rows[i];
    std::printf("layers %d: f=%.3f p=%.4f degree2=%d high=%d x%d scale=%d\n", layers, r.f, r.p, r.s.degree2, r.s.high, r.s.high_degree, r.scale);
  }
}
