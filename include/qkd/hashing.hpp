// Privacy amplification and verification.
//
// Privacy amplification multiplies the corrected key by a random Toeplitz matrix over GF(2), which
// removes what Eve may know. Done directly that costs n * l steps. Written as a polynomial product it
// costs n log n with a number theoretic transform. The products are counted in the integers mod
// p = 2^64 - 2^32 + 1, which is exact because a count is at most n, and the answer is the lowest bit.
#pragma once
#include <vector>

#include "qkd/common.hpp"

namespace qkd {

inline constexpr u64 kP = 0xffffffff00000001ull;

QKD_HD u64 add_p(u64 a, u64 b) {
  const u64 s = a + b;
  return s < a || s >= kP ? s - kP : s;
}
QKD_HD u64 sub_p(u64 a, u64 b) { return a >= b ? a - b : a - b + kP; }
QKD_HD u64 mul_p(u64 a, u64 b) {  // uses 2^64 = 2^32 - 1 and 2^96 = -1 mod p
  const u64 lo = a * b, hi = mulhi64(a, b);
  const u64 top = hi >> 32, mid = hi & 0xffffffffu;
  u64 r = lo - top;
  if (lo < top) r -= 0xffffffffu;
  const u64 m = mid * 0xffffffffu;
  u64 s = r + m;
  if (s < r) s += 0xffffffffu;
  return s >= kP ? s - kP : s;
}
u64 pow_p(u64 a, u64 e);

// Transform of size 2^log_n in passes of up to 16 points (Stockham's version, which needs no bit
// reversal). Each pass is n / radix independent butterflies.
struct NttPlan {
  int log_n;
  const u64* low;     // w^i for i < 4096, where w has order n
  const u64* high;    // w^(4096 i)
  u64 root16[8];      // powers of a 16th root of unity
};

QKD_HD u64 twiddle(const NttPlan& p, u64 e) {
  const u64 lo = p.low[e & 4095], hi = p.high[e >> 12];
  return e < 4096 ? lo : mul_p(lo, hi);
}

// Butterfly j of the pass that follows passes of combined size 2^log_done.
QKD_HD void butterfly(const NttPlan& p, const u64* in, u64* out, u64 j, int log_done, int log_r) {
  const int r = 1 << log_r;
  const u64 stride = u64(1) << (p.log_n - log_r), done = u64(1) << log_done, k = j & (done - 1);
  u64 v[16];
  const u64 w = twiddle(p, k << (p.log_n - log_done - log_r));
  u64 f = 1;
  for (int i = 0; i < r; ++i) {
    const u64 x = in[j + u64(i) * stride];
    v[i] = i == 0 || k == 0 ? x : mul_p(x, f = i == 1 ? w : mul_p(f, w));
  }
  for (int half = r / 2, step = 16 / r; half >= 1; half /= 2, step *= 2) {
    for (int s = 0; s < r; s += 2 * half) {
      for (int i = 0; i < half; ++i) {
        const u64 a = v[s + i], b = v[s + i + half];
        v[s + i] = add_p(a, b);
        const u64 d = sub_p(a, b);
        v[s + i + half] = i == 0 ? d : mul_p(d, p.root16[i * step]);
      }
    }
  }
  const u64 base = ((j >> log_done) << (log_done + log_r)) + k;
  for (int i = 0; i < r; ++i) {
    int rev = 0;
    for (int b = 0; b < log_r; ++b) rev |= ((i >> b) & 1) << (log_r - 1 - b);
    out[base + u64(rev) * done] = v[i];
  }
}

struct NttTables {
  std::vector<u64> low, high;
  NttPlan plan;
  explicit NttTables(int log_n);
};

// Smallest transform that holds n input and l output bits.
int transform_log2(std::size_t n, std::size_t l);
inline constexpr int kMaxLog2 = 27;

// Toeplitz seed: n + l - 1 public random bits. This one comes from the simulator's generator.
std::vector<u64> toeplitz_seed(std::size_t bits, u64 seed);

// 122-bit fingerprint for checking that both keys are equal: the key as a polynomial over the field
// with 2^61 - 1 elements, evaluated at two random points. Different keys collide with probability at
// most (words / 2^60)^2.
struct Fingerprint {
  u64 a, b;
  bool operator==(const Fingerprint& o) const { return a == o.a && b == o.b; }
};
inline constexpr int kFingerprintBits = 122;
Fingerprint fingerprint(const u64* key, std::size_t bits, u64 seed);

// Each corrected frame also gets a short tag. Now and then a decoder settles on a wrong bit string that
// has the right syndrome, and the tag catches it before it spoils the whole key.
inline constexpr int kFrameTagBits = 32;

}  // namespace qkd
