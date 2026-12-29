// The CUDA version of the three heavy steps. The arithmetic lives in the shared headers; this file only
// spreads it over threads.
#include <cuda_runtime.h>

#include <algorithm>
#include <stdexcept>

#include "qkd/pipeline.hpp"

namespace qkd {
namespace {

void check(cudaError_t e, const char* what) {
  if (e != cudaSuccess) throw std::runtime_error(std::string(what) + ": " + cudaGetErrorString(e));
}

template <class T>
class Buffer {
 public:
  explicit Buffer(std::size_t n) : n_(n) { check(cudaMalloc(&p_, std::max<std::size_t>(1, n) * sizeof(T)), "cudaMalloc"); }
  explicit Buffer(const std::vector<T>& v) : Buffer(v.size()) { upload(v.data(), v.size()); }
  ~Buffer() { cudaFree(p_); }
  Buffer(const Buffer&) = delete;
  Buffer& operator=(const Buffer&) = delete;
  T* get() const { return p_; }
  void upload(const T* h, std::size_t n) { check(cudaMemcpy(p_, h, n * sizeof(T), cudaMemcpyHostToDevice), "upload"); }
  void download(T* h, std::size_t n) const { check(cudaMemcpy(h, p_, n * sizeof(T), cudaMemcpyDeviceToHost), "download"); }
  void swap(Buffer& o) { std::swap(p_, o.p_), std::swap(n_, o.n_); }

 private:
  T* p_ = nullptr;
  std::size_t n_;
};

// --- pulses: one thread handles 8 words, which is 512 pulses ---
constexpr int kWordsPerThread = 8;

__global__ void simulate_kernel(Thresholds t, u64 seed, u64 first, u64 n, WordOut* out, unsigned long long* tally) {
  const u64 id = u64(blockIdx.x) * blockDim.x + threadIdx.x;
  u32 small[Tally::size] = {};
  for (int k = 0; k < kWordsPerThread; ++k) {
    const u64 w = id * kWordsPerThread + u64(k);
    if (w < n) out[w] = simulate_word(t, seed, first + w, small);
  }
  for (int k = 0; k < Tally::size; ++k) {
    if (small[k]) atomicAdd(&tally[k], (unsigned long long)small[k]);
  }
}

// --- decoding: one block per frame, one thread per row of a layer ---
__global__ void decode_kernel(const Edge* edges, const int* first, int layers, int scale16, int llr, const u64* syndromes,
                              const int* known_zeros, u64* bits, i16* totals, i16* messages, int n_edges, int* result) {
  const int frame = int(blockIdx.x), row = int(threadIdx.x);
  const u64* syn = syndromes + std::size_t(frame) * layers * (kZ / 64);
  u64* word = bits + std::size_t(frame) * (kFrame / 64);
  i16* total = totals + std::size_t(frame) * kFrame;
  i16* message = messages + std::size_t(frame) * n_edges * kZ;
  for (int c = 0; c < kColumns; ++c) {
    const int i = c * kZ + row;
    total[i] = i16(i >= kFrame - known_zeros[frame] ? kLlrMax : ((word[i / 64] >> (i % 64)) & 1) ? -llr : llr);
  }
  for (int e = 0; e < n_edges; ++e) message[std::size_t(e) * kZ + row] = 0;
  __syncthreads();
  int it = 0;
  bool ok = false;
  for (; it < kMaxIterations && !ok; ++it) {
    int violated = 0;
    for (int l = 0; l < layers; ++l) {
      const int s = int(syn[l * (kZ / 64) + row / 64] >> (row % 64)) & 1;
      violated += update_check(edges, first[l], first[l + 1], row, s, scale16, total, message);
      __syncthreads();  // the next layer reads what this one wrote
    }
    ok = __syncthreads_or(violated) == 0;
  }
  if (row < kFrame / 64 / 4) {  // 256 threads pack 4 words each
    for (int k = 0; k < 4; ++k) {
      const int w = 4 * row + k;
      u64 v = 0;
      for (int b = 0; b < 64; ++b) v |= u64(total[w * 64 + b] < 0) << b;
      word[w] = v;
    }
  }
  if (row == 0) {
    result[2 * frame] = ok;
    result[2 * frame + 1] = it;
  }
}

// --- transforms: one thread per butterfly ---
__global__ void butterfly_kernel(NttPlan p, const u64* in, u64* out, int done, int log_r, u64 n) {
  const u64 j = u64(blockIdx.x) * blockDim.x + threadIdx.x;
  if (j < n) butterfly(p, in, out, j, done, log_r);
}

__global__ void expand_kernel(const u64* bits, u64 count, u64* out, u64 size) {
  const u64 i = u64(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < size) out[i] = i < count ? (bits[i / 64] >> (i % 64)) & 1 : 0;
}

__global__ void multiply_kernel(u64* a, const u64* b, u64 scale, u64 size) {
  const u64 i = u64(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < size) a[i] = mul_p(mul_p(a[i], b[i]), scale);
}

__global__ void collect_kernel(const u64* a, u64 size, u64 n, u64 l, u64* out) {
  const u64 w = u64(blockIdx.x) * blockDim.x + threadIdx.x;
  if (w * 64 >= l) return;
  u64 v = 0;
  for (u64 b = 0; b < 64 && w * 64 + b < l; ++b) v |= (a[(size - (n - 1 + w * 64 + b)) & (size - 1)] & 1) << b;
  out[w] = v;
}

unsigned blocks(u64 threads, unsigned per_block) { return unsigned((threads + per_block - 1) / per_block); }
void finish(const char* what) {
  check(cudaGetLastError(), what);
  check(cudaDeviceSynchronize(), what);
}

class GpuBackend final : public Backend {
 public:
  GpuBackend() {
    cudaDeviceProp p;
    check(cudaGetDeviceProperties(&p, 0), "no CUDA device");
    name_ = p.name;
  }
  std::string name() const override { return name_; }

  void simulate(const Thresholds& t, u64 seed, u64 first, std::size_t n, WordOut* out, Tally& tally) override {
    if (!words_ || words_n_ < n) {
      words_ = std::make_unique<Buffer<WordOut>>(n);
      words_n_ = n;
    }
    std::vector<unsigned long long> sums(Tally::size);
    Buffer<unsigned long long> d(sums);
    simulate_kernel<<<blocks((n + kWordsPerThread - 1) / kWordsPerThread, 256), 256>>>(t, seed, first, n, words_->get(), d.get());
    finish("simulate");
    words_->download(out, n);
    d.download(sums.data(), sums.size());
    for (int k = 0; k < Tally::size; ++k) tally.v[k] += sums[k];
  }

  std::vector<DecodeResult> decode(const Code& code, double qber, Frames& f) override {
    const std::size_t n = f.known_zeros.size(), sw = std::size_t(code.syndrome_bits()) / 64;
    Buffer<Edge> edges(code.edges);
    Buffer<int> first(code.first), zeros(f.known_zeros), result(2 * n);
    Buffer<u64> syn(f.syndromes), bits(f.bits);
    Buffer<i16> totals(n * kFrame), messages(n * code.edges.size() * kZ);
    decode_kernel<<<unsigned(n), kZ>>>(edges.get(), first.get(), code.layers, code.scale16, channel_llr(qber), syn.get(), zeros.get(),
                                       bits.get(), totals.get(), messages.get(), int(code.edges.size()), result.get());
    finish("decode");
    const std::vector<u64> before = f.bits;
    std::vector<int> res(2 * n);
    bits.download(f.bits.data(), f.bits.size());
    result.download(res.data(), res.size());
    std::vector<DecodeResult> out(n);
    for (std::size_t i = 0; i < n; ++i) {  // the same final check as on the CPU
      u64* frame = &f.bits[i * (kFrame / 64)];
      const bool ok = res[2 * i] && syndrome(code, frame) == std::vector<u64>(f.syndromes.begin() + i * sw, f.syndromes.begin() + (i + 1) * sw);
      if (!ok) std::copy_n(&before[i * (kFrame / 64)], kFrame / 64, frame);
      out[i] = {ok, res[2 * i + 1]};
    }
    return out;
  }

  std::vector<u64> toeplitz(const std::vector<u64>& key, std::size_t n, const std::vector<u64>& seed, std::size_t l) override {
    const NttTables t(transform_log2(n, l));
    const u64 size = u64(1) << t.plan.log_n;
    Buffer<u64> low(t.low), high(t.high), dkey(key), dseed(seed), a(size), b(size), tmp(size);
    NttPlan plan = t.plan;
    plan.low = low.get(), plan.high = high.get();
    expand_kernel<<<blocks(size, 256), 256>>>(dkey.get(), n, a.get(), size);
    expand_kernel<<<blocks(size, 256), 256>>>(dseed.get(), n + l - 1, b.get(), size);
    transform(plan, a, tmp), transform(plan, b, tmp);
    multiply_kernel<<<blocks(size, 256), 256>>>(a.get(), b.get(), pow_p(size, kP - 2), size);
    transform(plan, a, tmp);
    std::vector<u64> out((l + 63) / 64);
    Buffer<u64> dout(out.size());
    collect_kernel<<<blocks(out.size(), 256), 256>>>(a.get(), size, n, l, dout.get());
    finish("privacy amplification");
    dout.download(out.data(), out.size());
    return out;
  }

 private:
  std::string name_;
  std::unique_ptr<Buffer<WordOut>> words_;
  std::size_t words_n_ = 0;

  static void transform(const NttPlan& p, Buffer<u64>& a, Buffer<u64>& tmp) {
    for (int done = 0; done < p.log_n;) {
      const int r = std::min(4, p.log_n - done);
      const u64 n = u64(1) << (p.log_n - r);
      butterfly_kernel<<<blocks(n, 256), 256>>>(p, a.get(), tmp.get(), done, r, n);
      a.swap(tmp);
      done += r;
    }
  }
};

}  // namespace

std::unique_ptr<Backend> make_gpu_backend() { return std::make_unique<GpuBackend>(); }

}  // namespace qkd
