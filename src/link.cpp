#include "qkd/link.hpp"

#include <algorithm>
#include <cmath>

namespace qkd {

double Link::fibre() const { return std::pow(10.0, -db_per_km * km / 10); }

namespace {
u64 threshold(double p) { return u64(std::llround(std::clamp(p, 0.0, 1.0) * 4294967296.0)); }
double poisson(double mu, int n) { return std::exp(-mu + n * std::log(mu) - std::lgamma(n + 1.0)); }
}  // namespace

Thresholds make_thresholds(const Link& k) {
  Thresholds t{};
  t.signal = threshold(k.p_signal);
  t.key_basis = threshold(k.p_key_basis);
  t.arrive = threshold(k.transmission());
  t.arrive_no_fibre = threshold(k.detector_efficiency);
  t.dark = threshold(1 - std::sqrt(1 - k.dark));  // per detector
  t.wrong = threshold(k.misalignment);
  t.eve_attacks = threshold(k.eve_fraction);
  t.eve = int(k.eve);
  for (int i = 0; i < 2; ++i) {
    double sum = 0;
    for (int n = 0; n < kMaxPhotons; ++n) t.photons[i][n] = threshold(sum += poisson(k.mu[i], n));
  }
  // Photon-number splitting. Eve wants Bob to see the usual number of signal clicks. She prefers pulses
  // with two or more photons, whose bits she learns, and lets single photons through only to fill up.
  const double want = 1 - std::exp(-k.mu[0] * k.transmission());
  double multi = 0;
  for (int n = 2; n < 40; ++n) multi += poisson(k.mu[0], n) * (1 - std::pow(1 - k.detector_efficiency, n - 1));
  const double single = poisson(k.mu[0], 1) * k.detector_efficiency;
  t.split_multi = threshold(want / multi);
  t.split_single = threshold((want - multi) / single);
  // Blinding. Eve sits next to Alice, where nothing is lost yet, and triggers Bob with twice the honest
  // probability, because half of the time she chose the other basis.
  for (int n = 0; n <= kMaxPhotons; ++n) {
    t.blind_click[n] = threshold(2 * (1 - std::pow(1 - k.transmission(), n) * (1 - k.dark)));
  }
  return t;
}

}  // namespace qkd
