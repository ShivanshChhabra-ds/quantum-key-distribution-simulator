// How many secret bits can be kept. Finite-size bound for 1-decoy BB84 from Wiesemann et al.,
// "A consolidated and accessible security proof for finite-size decoy-state quantum key distribution",
// Quantum 10, 2037 (2026), arXiv:2405.16578. tests/ compares it with the authors' own program.
#pragma once
#include "qkd/link.hpp"

namespace qkd {

struct Security {
  double correct = 1e-12;  // probability that the two keys differ unnoticed
  double secret = 1e-12;   // distance from a perfectly secret key
};

// Index 0 is the signal intensity, 1 the decoy. Doubles, so that expected values fit too.
struct Counts {
  double n_x[2], n_z[2], c_x[2], c_z[2];  // clicks and errors
  double total_x() const { return n_x[0] + n_x[1]; }
  double qber_x() const { return total_x() > 0 ? (c_x[0] + c_x[1]) / total_x() : 0; }
  double qber_z() const { return n_z[0] + n_z[1] > 0 ? (c_z[0] + c_z[1]) / (n_z[0] + n_z[1]) : 0; }
};

struct Bounds {
  double single_photon;  // at least this many X clicks came from exactly one photon
  double phase_error;    // at most this error rate, which limits what Eve knows about them
  double length;         // secret bits, 0 if none
};

double binary_entropy(double p);

// `leak` is every bit revealed about the key: error correction plus verification.
Bounds secret_length(const Counts& c, const Link& link, const Security& sec, double leak);

// Expected counts without an eavesdropper after `pulses` pulses.
Counts expected_counts(const Link& link, double pulses);

// Chooses intensities and probabilities that give the longest key for this distance and block size.
// `efficiency` is the assumed error-correction cost relative to the Shannon limit.
Link optimise(Link link, double pulses, const Security& sec, double efficiency);

}  // namespace qkd
