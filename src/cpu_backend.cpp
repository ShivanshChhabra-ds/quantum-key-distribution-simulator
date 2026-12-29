#include <algorithm>
#include <stdexcept>
#include <thread>

#include "qkd/pipeline.hpp"

namespace qkd {
namespace {

class CpuBackend final : public Backend {
 public:
  explicit CpuBackend(unsigned threads) : threads_(threads ? threads : std::max(1u, std::thread::hardware_concurrency())) {}
  std::string name() const override { return "cpu, " + std::to_string(threads_) + " threads"; }

  void simulate(const Thresholds& t, u64 seed, u64 first, std::size_t n, WordOut* out, Tally& tally) override {
    std::vector<Tally> part(threads_);
    split(n, [&](unsigned id, std::size_t lo, std::size_t hi) {
      Tally sum;
      for (std::size_t i = lo; i < hi; ++i) {
        u32 small[Tally::size] = {};
        out[i] = simulate_word(t, seed, first + i, small);
        for (int k = 0; k < Tally::size; ++k) sum.v[k] += small[k];
      }
      part[id] = sum;
    });
    for (const auto& p : part) {
      for (int k = 0; k < Tally::size; ++k) tally.v[k] += p.v[k];
    }
  }

  std::vector<DecodeResult> decode(const Code& code, double qber, Frames& f) override {
    std::vector<DecodeResult> r(f.known_zeros.size());
    const std::size_t sw = std::size_t(code.syndrome_bits()) / 64;
    split(r.size(), [&](unsigned, std::size_t lo, std::size_t hi) {
      for (std::size_t i = lo; i < hi; ++i) {
        r[i] = qkd::decode(code, &f.syndromes[i * sw], &f.bits[i * (kFrame / 64)], qber, f.known_zeros[i]);
      }
    });
    return r;
  }

  std::vector<u64> toeplitz(const std::vector<u64>& key, std::size_t n, const std::vector<u64>& seed, std::size_t l) override {
    const NttTables t(transform_log2(n, l));
    const std::size_t size = std::size_t(1) << t.plan.log_n;
    auto expand = [&](const std::vector<u64>& bits, std::size_t count) {
      std::vector<u64> v(size);
      for (std::size_t i = 0; i < count; ++i) v[i] = (bits[i / 64] >> (i % 64)) & 1;
      return v;
    };
    std::vector<u64> a = expand(key, n), b = expand(seed, n + l - 1), tmp(size);
    transform(t.plan, a, tmp), transform(t.plan, b, tmp);
    const u64 scale = pow_p(size, kP - 2);
    split(size, [&](unsigned, std::size_t lo, std::size_t hi) {
      for (std::size_t i = lo; i < hi; ++i) a[i] = mul_p(mul_p(a[i], b[i]), scale);
    });
    transform(t.plan, a, tmp);  // the inverse is the same transform read backwards
    std::vector<u64> out((l + 63) / 64);
    for (std::size_t i = 0; i < l; ++i) out[i / 64] |= (a[(size - (n - 1 + i)) & (size - 1)] & 1) << (i % 64);
    return out;
  }

 private:
  unsigned threads_;

  template <class Fn>
  void split(std::size_t n, Fn fn) {
    std::vector<std::thread> pool;
    for (unsigned t = 0; t < threads_; ++t) pool.emplace_back(fn, t, n * t / threads_, n * (t + 1) / threads_);
    for (auto& t : pool) t.join();
  }
  void transform(const NttPlan& p, std::vector<u64>& a, std::vector<u64>& tmp) {
    for (int done = 0; done < p.log_n;) {
      const int r = std::min(4, p.log_n - done);
      split(a.size() >> r, [&](unsigned, std::size_t lo, std::size_t hi) {
        for (std::size_t j = lo; j < hi; ++j) butterfly(p, a.data(), tmp.data(), j, done, r);
      });
      a.swap(tmp);
      done += r;
    }
  }
};

}  // namespace

std::unique_ptr<Backend> make_cpu_backend(unsigned threads) { return std::make_unique<CpuBackend>(threads); }
#ifndef QKD_WITH_CUDA
std::unique_ptr<Backend> make_gpu_backend() { throw std::runtime_error("built without CUDA"); }
#endif

}  // namespace qkd
