// Error correction with LDPC codes. Alice sends the syndrome of her bits, and Bob finds the bit string
// closest to his own that has the same syndrome.
//
// The codes are quasi-cyclic: a small base matrix in which every entry is a shifted Z x Z identity
// matrix. They are generated from (layers, seed), so nothing has to be stored or agreed in advance.
#pragma once
#include <vector>

#include "qkd/common.hpp"

namespace qkd {

inline constexpr int kZ = 512;                    // rows per layer, and threads per frame on the GPU
inline constexpr int kColumns = 128;              // base columns
inline constexpr int kFrame = kZ * kColumns;      // 65536 bits per frame
inline constexpr int kMinLayers = 6, kMaxLayers = 84;

struct Edge {
  u16 column, shift;
};

struct CodeShape {  // how many base columns have degree 2, and how many have a high degree
  int degree2, high, high_degree;
};

struct Code {
  int layers = 0;
  int scale16 = 13;               // min-sum messages are multiplied by scale16 / 16
  std::vector<int> first;   // edges of layer l are first[l] .. first[l + 1]
  std::vector<Edge> edges;
  int syndrome_bits() const { return layers * kZ; }
};

CodeShape default_shape(int layers);
Code make_code(int layers, CodeShape shape, u64 seed = 1);
inline Code make_code(int layers) { return make_code(layers, default_shape(layers)); }

// Fewest layers that decode reliably at this error rate, or 0 if there are none.
int layers_for(double qber);

std::vector<u64> syndrome(const Code& code, const u64* bits);

// Fixed-point log-likelihood ratios. Integers make the CPU and the GPU agree exactly.
inline constexpr int kLlrMax = 8191;
inline constexpr int kLlrOne = 64;  // LLR of 1.0
QKD_HD int clamp_llr(int x) { return x > kLlrMax ? kLlrMax : x < -kLlrMax ? -kLlrMax : x; }
int channel_llr(double qber);

// One check of one layer: normalised min-sum, layered schedule. All kZ rows of a layer touch different
// bits, so they can run in parallel. `total` is indexed by bit, `message` by edge * kZ + row.
QKD_HD int bit_index(Edge e, int row) { return e.column * kZ + ((row + e.shift) & (kZ - 1)); }

// Returns 1 if the check was violated before the update.
QKD_HD int update_check(const Edge* edges, int first, int last, int row, int syndrome_bit, int scale16, i16* total,
                        i16* message) {
  int min1 = 32767, min2 = 32767, where = -1, sign = syndrome_bit, parity = syndrome_bit;
  for (int e = first; e < last; ++e) {
    const int t = total[bit_index(edges[e], row)];
    const int v = t - message[std::size_t(e) * kZ + row];
    const int a = v < 0 ? -v : v;
    sign ^= v < 0;
    parity ^= t < 0;
    if (a < min1) {
      min2 = min1;
      min1 = a;
      where = e;
    } else if (a < min2) {
      min2 = a;
    }
  }
  min1 = (min1 * scale16) >> 4;
  min2 = (min2 * scale16) >> 4;
  for (int e = first; e < last; ++e) {
    const int i = bit_index(edges[e], row);
    const std::size_t k = std::size_t(e) * kZ + row;
    const int v = total[i] - message[k];
    const int m = e == where ? min2 : min1;
    const int out = clamp_llr((sign ^ (v < 0)) ? -m : m);
    message[k] = i16(out);
    total[i] = i16(clamp_llr(v + out));
  }
  return parity;
}

inline constexpr int kMaxIterations = 100;

struct DecodeResult {
  bool ok;
  int iterations;
};

// Corrects `bits` in place. The last `known_zeros` bits are known to be zero on both sides, which is
// how a partly filled frame is handled.
DecodeResult decode(const Code& code, const u64* syndrome, u64* bits, double qber, int known_zeros = 0);

}  // namespace qkd
