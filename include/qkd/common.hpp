// Everything in include/qkd marked QKD_HD is compiled for both the CPU and CUDA, so both give the same
// result bit for bit.
#pragma once
#include <cstddef>
#include <cstdint>

#if defined(__CUDACC__)
#define QKD_HD __host__ __device__ __forceinline__
#else
#define QKD_HD inline
#endif

namespace qkd {

using u8 = std::uint8_t;
using i16 = std::int16_t;
using u16 = std::uint16_t;
using u32 = std::uint32_t;
using u64 = std::uint64_t;

QKD_HD u32 mulhi32(u32 a, u32 b) { return u32((u64(a) * b) >> 32); }

QKD_HD u64 mulhi64(u64 a, u64 b) {
#if defined(__CUDA_ARCH__)
  return __umul64hi(a, b);
#else
  return u64((static_cast<unsigned __int128>(a) * b) >> 64);
#endif
}

struct Words4 {
  u32 w[4];
};

// Philox4x32-10 (Salmon et al., 2011). A counter-based generator: the numbers for pulse i depend only
// on the seed and i, so the work can be split in any way. Good for simulation, not for real keys.
QKD_HD Words4 philox(u64 seed, u64 counter, u32 stream) {
  u32 c0 = u32(counter), c1 = u32(counter >> 32), c2 = stream, c3 = 0;
  u32 k0 = u32(seed), k1 = u32(seed >> 32);
  for (int r = 0; r < 10; ++r) {
    const u32 h0 = mulhi32(0xD2511F53u, c0), l0 = 0xD2511F53u * c0;
    const u32 h1 = mulhi32(0xCD9E8D57u, c2), l1 = 0xCD9E8D57u * c2;
    c0 = h1 ^ c1 ^ k0;
    c1 = l1;
    c2 = h0 ^ c3 ^ k1;
    c3 = l0;
    k0 += 0x9E3779B9u;
    k1 += 0xBB67AE85u;
  }
  return {{c0, c1, c2, c3}};
}

}  // namespace qkd
