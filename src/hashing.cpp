#include "qkd/hashing.hpp"

#include <algorithm>
#include <stdexcept>

namespace qkd {

u64 pow_p(u64 a, u64 e) {
  u64 r = 1;
  for (; e; e >>= 1, a = mul_p(a, a)) {
    if (e & 1) r = mul_p(r, a);
  }
  return r;
}

NttTables::NttTables(int log_n) {
  if (log_n < 4 || log_n > kMaxLog2) throw std::invalid_argument("transform size out of range");
  const u64 w = pow_p(7, (kP - 1) >> log_n);  // 7 generates the multiplicative group
  low.resize(4096), high.resize(std::max(1, 1 << std::max(0, log_n - 12)));
  u64 x = 1;
  for (auto& v : low) v = x, x = mul_p(x, w);
  const u64 step = x;
  x = 1;
  for (auto& v : high) v = x, x = mul_p(x, step);
  plan.log_n = log_n;
  plan.low = low.data();
  plan.high = high.data();
  const u64 r16 = pow_p(7, (kP - 1) >> 4);
  for (int i = 0; i < 8; ++i) plan.root16[i] = pow_p(r16, u64(i));
}

int transform_log2(std::size_t n, std::size_t l) {
  int k = 4;
  while ((std::size_t(1) << k) < n + l - 1) ++k;  // wrapped terms land below the outputs we read
  return k;
}

std::vector<u64> toeplitz_seed(std::size_t bits, u64 seed) {
  std::vector<u64> v((bits + 63) / 64);
  for (std::size_t i = 0; i < v.size(); ++i) {
    const Words4 r = philox(seed, i, 100);
    v[i] = r.w[0] | u64(r.w[1]) << 32;
  }
  if (bits % 64) v.back() &= (u64(1) << (bits % 64)) - 1;
  return v;
}

Fingerprint fingerprint(const u64* key, std::size_t bits, u64 seed) {
  constexpr u64 m = (u64(1) << 61) - 1;
  auto mul = [](u64 a, u64 b) {
    const unsigned __int128 t = static_cast<unsigned __int128>(a) * b;
    u64 r = (u64(t) & m) + u64(t >> 61);
    return r >= m ? r - m : r;
  };
  const Words4 r = philox(seed, 0, 101);
  const u64 x[2] = {(r.w[0] | u64(r.w[1]) << 32) % m, (r.w[2] | u64(r.w[3]) << 32) % m};
  u64 h[2] = {1, 1};
  for (std::size_t w = 0; w < (bits + 63) / 64; ++w) {
    for (u64 half : {key[w] & 0xffffffffu, key[w] >> 32}) {  // 32 bits per coefficient
      for (int i = 0; i < 2; ++i) h[i] = (mul(h[i], x[i]) + half) % m;
    }
  }
  return {h[0], h[1]};
}

}  // namespace qkd
