// The whole protocol, from pulses to a shared key.
#pragma once
#include <memory>
#include <string>
#include <vector>

#include "qkd/hashing.hpp"
#include "qkd/keyrate.hpp"
#include "qkd/ldpc.hpp"
#include "qkd/link.hpp"

namespace qkd {

struct Frames {  // equal-sized frames that use the same code
  std::vector<u64> bits;       // kFrame / 64 words per frame, corrected in place
  std::vector<u64> syndromes;  // code.syndrome_bits() / 64 words per frame
  std::vector<int> known_zeros;
};

// The three heavy steps. The CPU and GPU versions return identical results.
class Backend {
 public:
  virtual ~Backend() = default;
  virtual std::string name() const = 0;
  // Simulates pulses [64 * first, 64 * (first + n)); out has n entries.
  virtual void simulate(const Thresholds& t, u64 seed, u64 first, std::size_t n, WordOut* out, Tally& tally) = 0;
  virtual std::vector<DecodeResult> decode(const Code& code, double qber, Frames& frames) = 0;
  virtual std::vector<u64> toeplitz(const std::vector<u64>& key, std::size_t n, const std::vector<u64>& seed,
                                    std::size_t l) = 0;
};
std::unique_ptr<Backend> make_cpu_backend(unsigned threads = 0);
std::unique_ptr<Backend> make_gpu_backend();  // throws if there is no GPU or it was built without CUDA

struct Result {
  std::string status;  // "key" or the reason for aborting
  u64 pulses = 0;
  std::size_t sifted = 0;
  Counts counts{};
  Bounds bounds{};
  Tally tally{};       // includes what Eve really learned
  double leak = 0, efficiency = 0;
  int frames = 0, failed_frames = 0, layers = 0;
  double planned_length = 0;
  std::vector<u64> alice_key, bob_key;
  std::size_t key_bits = 0;
  double seconds_simulate = 0, seconds_correct = 0, seconds_amplify = 0;
};

// The key length is fixed before the run, from the expected behaviour of the honest link. If the
// observed counts do not support that length, the run aborts.
double plan_length(const Link& honest, double pulses, const Security& sec);

Result run(Backend& backend, const Link& link, u64 pulses, u64 seed, const Security& sec = {});

}  // namespace qkd
