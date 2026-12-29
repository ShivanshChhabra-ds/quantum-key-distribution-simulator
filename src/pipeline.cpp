#include "qkd/pipeline.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

namespace qkd {
namespace {

constexpr int kFrameWords = kFrame / 64;
constexpr std::size_t kBatchWords = std::size_t(1) << 20;  // 67 million pulses at a time

double seconds() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

struct BitVector {
  std::vector<u64> w;
  std::size_t n = 0;
  void append(u64 bits, u64 mask) {  // the bits selected by mask, in order
    for (; mask; mask &= mask - 1) {
      if (n % 64 == 0) w.push_back(0);
      w.back() |= ((bits >> __builtin_ctzll(mask)) & 1) << (n % 64);
      ++n;
    }
  }
};

// The code to use at an estimated error rate, with some room for the spread from frame to frame.
int pick_layers(double qber) { return layers_for(qber + std::sqrt(qber / kFrame)); }

u32 frame_tag(const u64* frame, u64 seed, int index) { return u32(fingerprint(frame, kFrame, seed + 7919 * u64(index + 1)).a); }

}  // namespace

double plan_length(const Link& link, double pulses, const Security& sec) {
  // Allow every count to be three standard deviations worse than expected.
  Counts c = expected_counts(link, pulses);
  const int layers = pick_layers(c.qber_z() + 2 * std::sqrt(c.qber_z() / std::max(1.0, c.n_z[0] + c.n_z[1])));
  if (layers == 0) return 0;
  c.n_x[1] -= 3 * std::sqrt(c.n_x[1]), c.n_z[1] -= 3 * std::sqrt(c.n_z[1]);
  c.n_x[0] += 3 * std::sqrt(c.n_x[0]), c.n_z[0] += 3 * std::sqrt(c.n_z[0]);
  c.c_z[0] += 3 * std::sqrt(c.c_z[0]), c.c_z[1] -= std::min(c.c_z[1], 3 * std::sqrt(c.c_z[1]));
  const double frames = std::ceil(c.total_x() / kFrame);
  const double failed = std::ceil(0.02 * frames);  // frames that do not decode are published in full
  const double leak = frames * (layers * kZ + kFrameTagBits) + failed * kFrame + kFingerprintBits;
  return std::floor(secret_length(c, link, sec, leak).length);
}

Result run(Backend& backend, const Link& link, u64 pulses, u64 seed, const Security& sec) {
  Result r;
  r.pulses = pulses = (pulses + 63) / 64 * 64;
  Link honest = link;
  honest.eve = Eve::none;
  r.planned_length = plan_length(honest, double(pulses), sec);

  // 1. Pulses, clicks and sifting.
  double t0 = seconds();
  const Thresholds th = make_thresholds(link);
  BitVector alice, bob, decoy;
  std::vector<WordOut> out(std::min<std::size_t>(kBatchWords, pulses / 64));
  for (u64 first = 0; first < pulses / 64; first += out.size()) {
    const std::size_t n = std::min<u64>(out.size(), pulses / 64 - first);
    backend.simulate(th, seed, first, n, out.data(), r.tally);
    for (std::size_t i = 0; i < n; ++i) {
      if (!out[i].kept) continue;
      alice.append(out[i].alice, out[i].kept);
      bob.append(out[i].bob, out[i].kept);
      decoy.append(out[i].decoy, out[i].kept);
    }
  }
  r.sifted = alice.n;
  r.seconds_simulate = seconds() - t0;
  Counts& c = r.counts;
  for (int i = 0; i < 2; ++i) {
    c.n_x[i] = double(r.tally.v[i]);
    c.n_z[i] = double(r.tally.v[2 + i]);
    c.c_z[i] = double(r.tally.v[Tally::errors + i]);
  }
  auto stop = [&](std::string why) {
    r.status = std::move(why);
    return r;
  };
  if (r.planned_length <= 0) return stop("no key is possible at this distance and block size");
  if (r.sifted == 0) return stop("no clicks");

  // 2. Error correction, frame by frame. The error rate is estimated from the Z basis.
  t0 = seconds();
  const double nz = c.n_z[0] + c.n_z[1];
  const double qber = std::max(1e-4, c.qber_z() + 2 * std::sqrt(c.qber_z() / std::max(1.0, nz)));
  r.layers = pick_layers(qber);
  if (r.layers == 0) return stop("too many errors to correct");
  const Code code = make_code(r.layers);
  r.frames = int((r.sifted + kFrame - 1) / kFrame);
  alice.w.resize(std::size_t(r.frames) * kFrameWords), bob.w.resize(alice.w.size()), decoy.w.resize(alice.w.size());
  std::vector<u64> fixed = bob.w;
  constexpr int kFramesPerBatch = 256;
  for (int f0 = 0; f0 < r.frames; f0 += kFramesPerBatch) {
    const int n = std::min(kFramesPerBatch, r.frames - f0);
    Frames batch;
    const auto at = [&](std::vector<u64>& v, int f) { return v.begin() + std::ptrdiff_t(f) * kFrameWords; };
    batch.bits.assign(at(bob.w, f0), at(bob.w, f0 + n));
    for (int f = f0; f < f0 + n; ++f) {
      const auto s = syndrome(code, &alice.w[std::size_t(f) * kFrameWords]);
      batch.syndromes.insert(batch.syndromes.end(), s.begin(), s.end());
      batch.known_zeros.push_back(int(std::max<std::int64_t>(0, std::int64_t(f + 1) * kFrame - std::int64_t(r.sifted))));
    }
    const auto results = backend.decode(code, qber, batch);
    for (int i = 0; i < n; ++i) {
      const u64* corrected = &batch.bits[std::size_t(i) * kFrameWords];
      r.leak += code.syndrome_bits() + kFrameTagBits;
      if (results[i].ok && frame_tag(corrected, seed, f0 + i) == frame_tag(&alice.w[std::size_t(f0 + i) * kFrameWords], seed, f0 + i)) {
        std::copy_n(corrected, kFrameWords, at(fixed, f0 + i));
      } else {  // Alice publishes the frame. It adds nothing secret but keeps the error count exact.
        std::copy_n(at(alice.w, f0 + i), kFrameWords, at(fixed, f0 + i));
        r.leak += kFrame - batch.known_zeros[i];
        ++r.failed_frames;
      }
    }
  }
  r.leak += kFingerprintBits;
  r.seconds_correct = seconds() - t0;
  if (!(fingerprint(alice.w.data(), r.sifted, seed) == fingerprint(fixed.data(), r.sifted, seed))) return stop("keys differ after correction");

  // Bob now knows where his errors were.
  c.c_x[0] = c.c_x[1] = 0;
  for (std::size_t i = 0; i < fixed.size(); ++i) {
    const u64 e = fixed[i] ^ bob.w[i];
    c.c_x[1] += __builtin_popcountll(e & decoy.w[i]);
    c.c_x[0] += __builtin_popcountll(e & ~decoy.w[i]);
  }
  r.efficiency = r.leak / (double(r.sifted) * binary_entropy(c.qber_x()));

  // 3. Does the evidence support the planned length?
  r.bounds = secret_length(c, link, sec, r.leak);
  if (r.bounds.length < r.planned_length) return stop("abort: Eve may know too much");

  // 4. Privacy amplification.
  t0 = seconds();
  r.key_bits = std::size_t(r.planned_length);
  if (transform_log2(r.sifted, r.key_bits) > kMaxLog2) throw std::runtime_error("block too large: use fewer pulses");
  const auto matrix = toeplitz_seed(r.sifted + r.key_bits - 1, seed);
  r.alice_key = backend.toeplitz(alice.w, r.sifted, matrix, r.key_bits);
  r.bob_key = backend.toeplitz(fixed, r.sifted, matrix, r.key_bits);
  r.seconds_amplify = (seconds() - t0) / 2;  // each side does it once
  r.status = r.alice_key == r.bob_key ? "key" : "keys differ";
  return r;
}

}  // namespace qkd
