#include "qkd/ldpc.hpp"

#include <algorithm>
#include <cmath>
#include <random>
#include <set>
#include <stdexcept>

namespace qkd {

Code make_code(int layers, CodeShape shape, u64 seed) {
  if (layers < kMinLayers || layers > kMaxLayers) throw std::invalid_argument("LDPC layers out of range");
  std::mt19937_64 rng(seed * 1000003 + u64(layers));
  std::vector<std::vector<Edge>> rows(layers);
  std::vector<std::vector<std::pair<int, int>>> column(kColumns);  // (layer, shift)

  // Column degrees: a staircase of degree 2, then the high-degree columns, then degree 3.
  std::vector<int> degree(kColumns, 3);
  const int d2 = std::min(shape.degree2, layers - 1);
  for (int c = 0; c < d2; ++c) degree[c] = 2;
  for (int c = d2; c < d2 + shape.high; ++c) degree[c] = std::min(shape.high_degree, layers);

  auto four_cycle = [&](int layer, int shift, const std::vector<std::pair<int, int>>& mine) {
    for (const auto& [l2, s2] : mine) {
      for (const Edge& a : rows[layer]) {
        for (const auto& [l3, s3] : column[a.column]) {
          if (l3 == l2 && ((shift - s2 - a.shift + s3) & (kZ - 1)) == 0) return true;
        }
      }
    }
    return false;
  };
  for (int c = 0; c < kColumns; ++c) {
    std::set<int> used;
    for (int k = 0; k < degree[c]; ++k) {
      int layer;
      if (c < d2) {
        layer = c + k;  // staircase
      } else {          // the emptiest layer not used yet, ties broken at random
        std::vector<int> best;
        for (int l = 0; l < layers; ++l) {
          if (used.count(l)) continue;
          if (best.empty() || rows[l].size() < rows[best[0]].size()) best.assign(1, l);
          else if (rows[l].size() == rows[best[0]].size()) best.push_back(l);
        }
        layer = best[rng() % best.size()];
      }
      used.insert(layer);
      int shift = int(rng() % kZ);
      for (int tries = 0; tries < 200 && four_cycle(layer, shift, column[c]); ++tries) shift = int(rng() % kZ);
      column[c].push_back({layer, shift});
    }
    for (const auto& [l, s] : column[c]) rows[l].push_back({u16(c), u16(s)});
  }
  Code code;
  code.layers = layers;
  // Checks with fewer bits need less damping, and codes with more layers have smaller checks.
  code.scale16 = layers <= 30 ? 12 : layers <= 55 ? 13 : 14;
  code.first.push_back(0);
  for (const auto& r : rows) {
    code.edges.insert(code.edges.end(), r.begin(), r.end());
    code.first.push_back(int(code.edges.size()));
  }
  return code;
}

std::vector<u64> syndrome(const Code& code, const u64* bits) {
  std::vector<u64> s(std::size_t(code.syndrome_bits()) / 64);
  for (int l = 0; l < code.layers; ++l) {
    for (int e = code.first[l]; e < code.first[l + 1]; ++e) {
      const u64* col = bits + code.edges[e].column * (kZ / 64);  // add this column, rotated by its shift
      const int word = code.edges[e].shift / 64, bit = code.edges[e].shift % 64;
      for (int w = 0; w < kZ / 64; ++w) {
        u64 v = col[(w + word) % (kZ / 64)] >> bit;
        if (bit) v |= col[(w + word + 1) % (kZ / 64)] << (64 - bit);
        s[std::size_t(l) * (kZ / 64) + w] ^= v;
      }
    }
  }
  return s;
}

int channel_llr(double qber) {
  qber = std::clamp(qber, 1e-4, 0.49);
  return std::max(1, int(std::lround(kLlrOne * std::log((1 - qber) / qber))));
}

DecodeResult decode(const Code& code, const u64* syn, u64* bits, double qber, int known_zeros) {
  std::vector<i16> total(kFrame), message(code.edges.size() * kZ);
  const int llr = channel_llr(qber);
  for (int i = 0; i < kFrame; ++i) {
    total[i] = i16(i >= kFrame - known_zeros ? kLlrMax : ((bits[i / 64] >> (i % 64)) & 1) ? -llr : llr);
  }
  int it = 0;
  bool ok = false;
  for (; it < kMaxIterations && !ok; ++it) {
    int violated = 0;
    for (int l = 0; l < code.layers; ++l) {
      for (int row = 0; row < kZ; ++row) {
        const int r = l * kZ + row;
        violated += update_check(code.edges.data(), code.first[l], code.first[l + 1], row,
                                 int(syn[r / 64] >> (r % 64)) & 1, code.scale16, total.data(), message.data());
      }
    }
    ok = violated == 0;
  }
  std::vector<u64> out(kFrame / 64);
  for (int i = 0; i < kFrame; ++i) out[i / 64] |= u64(total[i] < 0) << (i % 64);
  ok = ok && syndrome(code, out.data()) == std::vector<u64>(syn, syn + code.syndrome_bits() / 64);
  if (ok) std::copy(out.begin(), out.end(), bits);
  return {ok, it};
}

}  // namespace qkd

namespace qkd {

// Fitted by eye to the best shapes that tools/design_codes.cpp found at 10, 20, 40 and 64 layers.
CodeShape default_shape(int layers) {
  return {std::max(1, layers * 2 / 3), std::clamp(35 - layers / 3, 16, 32), 10};
}

int layers_for(double qber) {
  static const double limit[] = {
#include "ldpc_limits.inc"
  };
  for (int l = kMinLayers; l <= kMaxLayers; ++l) {
    if (limit[l - kMinLayers] >= qber) return l;
  }
  return 0;  // too noisy
}

}  // namespace qkd
