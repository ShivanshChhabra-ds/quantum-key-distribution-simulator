// The physical link: a laser that sends weak pulses, a fibre that loses photons, two noisy detectors,
// and optionally an eavesdropper. Every pulse is simulated photon by photon.
//
// Protocol: BB84 with one decoy state. The X basis makes the key and the Z basis estimates what Eve
// could know. Each pulse has mean photon number mu[0] (signal) or mu[1] (decoy).
#pragma once
#include "qkd/common.hpp"

namespace qkd {

enum class Eve : int {
  none,
  intercept,  // measures a fraction of the pulses in a random basis and sends copies
  split,      // photon-number splitting: keeps one photon of every multi-photon pulse
  blind,      // controls Bob's detectors with bright light
};

struct Link {
  double mu[2] = {0.5, 0.15};
  double p_signal = 0.7;      // probability of mu[0]
  double p_key_basis = 0.9;   // probability of the X basis, for Alice and for Bob
  double km = 50;
  double db_per_km = 0.2;
  double detector_efficiency = 0.2;
  double dark = 6e-7;         // probability of a dark count per pulse, both detectors together
  double misalignment = 0.01; // probability that a photon goes to the wrong detector
  Eve eve = Eve::none;
  double eve_fraction = 1;    // intercept only: share of pulses attacked

  double fibre() const;       // probability that a photon survives the fibre
  double transmission() const { return fibre() * detector_efficiency; }
};

inline constexpr int kMaxPhotons = 12;

// The same numbers as 32-bit thresholds: "random word < threshold" has the wanted probability.
struct Thresholds {
  u64 signal, key_basis, arrive, arrive_no_fibre, dark, wrong, eve_attacks;
  u64 photons[2][kMaxPhotons];  // cumulative Poisson distribution
  u64 split_single, split_multi;
  u64 blind_click[kMaxPhotons + 1];
  int eve;
};
Thresholds make_thresholds(const Link& link);

// What Alice and Bob can count, plus the truth that only a simulator knows.
struct Tally {
  enum { sifted = 0, errors = 4, truth = 8, size = 16 };
  // [0..3]  sifted clicks: X signal, X decoy, Z signal, Z decoy
  // [4..5]  errors in Z: signal, decoy
  // [8..9]  X clicks that came from 0 and from 1 photon
  // [10]    X clicks whose bit Eve knows
  // [11]    Z errors from 1 photon, [12] Z clicks from 1 photon, [13] Z clicks from 0 photons
  u64 v[size] = {};
};

struct WordOut {  // 64 pulses. Bits are only meaningful where `kept` is set.
  u64 kept, alice, bob, decoy;
};

QKD_HD bool below(u32 r, u64 threshold) { return r < threshold; }

// Pulse number `i`. Adds to the tally and, for a sifted X click, to `out` at position `bit`.
QKD_HD void simulate_pulse(const Thresholds& t, u64 seed, u64 i, int bit, WordOut& out, u32* tally) {
  const Words4 a = philox(seed, i, 0);
  const int decoy = below(a.w[0], t.signal) ? 0 : 1;
  int sent = 0;
  while (sent < kMaxPhotons && !below(a.w[1], t.photons[decoy][sent])) ++sent;
  bool click[2] = {below(a.w[2], t.dark), below(a.w[3], t.dark)};

  // How many photons reach a working detector.
  int in_flight = sent;
  u64 arrive = t.arrive;
  bool attacked = false, eve_has_photon = false;
  Words4 e{};
  if (t.eve != int(Eve::none)) e = philox(seed, i, 20);
  if (t.eve == int(Eve::intercept)) {
    attacked = sent > 0 && below(e.w[0], t.eve_attacks);
  } else if (t.eve == int(Eve::split)) {
    arrive = t.arrive_no_fibre;  // Eve replaces the fibre with a perfect one
    if (sent >= 2) {
      eve_has_photon = true;
      in_flight = below(e.w[0], t.split_multi) ? sent - 1 : 0;
    } else if (sent == 1 && !below(e.w[0], t.split_single)) {
      in_flight = 0;
    }
  } else if (t.eve == int(Eve::blind)) {
    // Bob clicks only when Eve wants him to, and only if he chose her basis.
    if (!below(e.w[0], t.blind_click[sent])) return;
    click[0] = click[1] = false;
    in_flight = 0;
  }
  int arrived = 0;
  for (int k = 0; k < in_flight; ++k) {
    const Words4 r = philox(seed, i, 1 + u32(k) / 4);
    arrived += below(r.w[k % 4], arrive);
  }
  if (arrived == 0 && !click[0] && !click[1] && t.eve != int(Eve::blind)) return;

  const Words4 c = philox(seed, i, 8);
  const int basis = below(c.w[0], t.key_basis) ? 0 : 1;  // 0 is X
  if (basis != (below(c.w[1], t.key_basis) ? 0 : 1)) return;  // different bases: sifted out
  const int bit_a = int(c.w[2] & 1);
  int bit_sent = bit_a;
  bool random_result = false, eve_knows = eve_has_photon;
  if (t.eve == int(Eve::intercept) && attacked) {
    const bool right_basis = (e.w[1] & 1) == 0;  // Eve picks X or Z with equal probability
    if (right_basis) {
      eve_knows = true;
    } else {
      random_result = true;  // her copy carries nothing in Bob's basis
    }
  } else if (t.eve == int(Eve::blind)) {
    if (e.w[1] & 1) return;  // wrong basis: no click at all
    const int eve_bit = sent == 0 ? int(e.w[2] & 1) : bit_a ^ int(below(e.w[2], t.wrong));  // imitates noise
    click[eve_bit] = true;
    eve_knows = true;
  }
  for (int k = 0; k < arrived; ++k) {
    const Words4 r = philox(seed, i, 9 + u32(k) / 4);
    const int d = random_result ? int(r.w[k % 4] & 1) : bit_sent ^ int(below(r.w[k % 4], t.wrong));
    click[d] = true;
  }
  const int bit_b = click[0] && click[1] ? int(c.w[3] & 1) : int(click[1]);  // double click: random bit

  const int error = bit_a ^ bit_b;
  ++tally[2 * basis + decoy];
  if (basis == 0) {
    out.kept |= u64(1) << bit;
    out.alice |= u64(bit_a) << bit;
    out.bob |= u64(bit_b) << bit;
    out.decoy |= u64(decoy) << bit;
    if (sent < 2) ++tally[Tally::truth + sent];
    tally[Tally::truth + 2] += eve_knows;
  } else {
    tally[Tally::errors + decoy] += u32(error);
    tally[Tally::truth + 3] += u32(error && sent == 1);
    tally[Tally::truth + 4] += sent == 1;
    tally[Tally::truth + 5] += sent == 0;
  }
}

QKD_HD WordOut simulate_word(const Thresholds& t, u64 seed, u64 word, u32* tally) {
  WordOut out{0, 0, 0, 0};
  for (int b = 0; b < 64; ++b) simulate_pulse(t, seed, word * 64 + u64(b), b, out, tally);
  return out;
}

}  // namespace qkd
