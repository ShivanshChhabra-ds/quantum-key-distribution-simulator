#include "qkd/keyrate.hpp"

#include <algorithm>
#include <cmath>
#include <random>

namespace qkd {

double binary_entropy(double p) {
  return p <= 0 || p >= 1 ? 0 : -p * std::log2(p) - (1 - p) * std::log2(1 - p);
}

Bounds secret_length(const Counts& c, const Link& k, const Security& sec, double leak) {
  const double m1 = k.mu[0], m2 = k.mu[1], p1 = k.p_signal, p2 = 1 - p1, eps = sec.secret / 15;
  if (m1 <= m2 || c.total_x() <= 0 || c.n_z[0] + c.n_z[1] <= 0) return {0, 0.5, 0};
  const double tau0 = p1 * std::exp(-m1) + p2 * std::exp(-m2);  // probability of 0 and of 1 photon
  const double tau1 = p1 * std::exp(-m1) * m1 + p2 * std::exp(-m2) * m2;
  auto hoeffding = [&](double n) { return std::sqrt(n * std::log(1 / eps) / 2); };

  auto single_photons = [&](const double* n, const double* err) {
    const double total = n[0] + n[1], errors = err[0] + err[1], d = hoeffding(total), de = hoeffding(errors);
    const double high1 = std::clamp(n[0] + d, 0.0, total), low2 = std::clamp(n[1] - d, 0.0, total);
    const double e1 = std::clamp(err[0] + de, 0.0, errors), e2 = std::clamp(err[1] + de, 0.0, errors);
    // Empty pulses give random bits, so half of their clicks are errors. That bounds how many there are.
    const double empty = std::clamp(std::min(2 * (tau0 * std::exp(m1) / p1 * e1 + d), 2 * (tau0 * std::exp(m2) / p2 * e2 + d)),
                                    0.0, total);
    const double s1 = m1 * tau1 / (m2 * (m1 - m2)) *
                      (std::exp(m2) * low2 / p2 - m2 * m2 / (m1 * m1) * std::exp(m1) * high1 / p1 -
                       (m1 * m1 - m2 * m2) / (m1 * m1 * tau0) * empty);
    return std::clamp(s1, 0.0, total);
  };
  const double sx = single_photons(c.n_x, c.c_x), sz = single_photons(c.n_z, c.c_z);
  if (sx <= 0 || sz <= 0) return {sx, 0.5, 0};

  const double errors = c.c_z[0] + c.c_z[1], de = hoeffding(errors);
  const double wrong = std::clamp(tau1 / (m1 - m2) * (std::exp(m1) * std::clamp(c.c_z[0] + de, 0.0, errors) / p1 -
                                                      std::exp(m2) * std::clamp(c.c_z[1] - de, 0.0, errors) / p2),
                                  0.0, c.n_z[0] + c.n_z[1]);
  const double rate = std::min(0.5, wrong / sz);
  // Serfling's inequality carries the error rate over from the Z clicks to the X clicks.
  const double gap = std::sqrt((sx + sz) / (sx * sz) * (sx + 1) / sx * std::log(1 / eps));
  const double phase = std::min(0.5, rate + gap);
  const double length = sx * (1 - binary_entropy(phase)) - leak - 4 * std::log2(15 / (sec.secret * std::pow(2, 0.25)));
  return {sx, phase, std::max(0.0, length)};
}

Counts expected_counts(const Link& k, double pulses) {
  Counts c{};
  const double pxx = k.p_key_basis * k.p_key_basis, pzz = (1 - k.p_key_basis) * (1 - k.p_key_basis);
  for (int i = 0; i < 2; ++i) {
    const double p = i == 0 ? k.p_signal : 1 - k.p_signal;
    const double light = 1 - std::exp(-k.mu[i] * k.transmission());
    const double click = 1 - (1 - light) * (1 - k.dark), error = light * k.misalignment + k.dark / 2;
    c.n_x[i] = pulses * pxx * p * click;
    c.n_z[i] = pulses * pzz * p * click;
    c.c_x[i] = pulses * pxx * p * error;
    c.c_z[i] = pulses * pzz * p * error;
  }
  return c;
}

Link optimise(Link best, double pulses, const Security& sec, double f) {
  auto score = [&](const Link& k) {
    const Counts c = expected_counts(k, pulses);
    return secret_length(c, k, sec, f * c.total_x() * binary_entropy(c.qber_x()) + std::log2(2 / sec.correct)).length;
  };
  std::mt19937_64 rng(1);
  std::uniform_real_distribution<double> u(0, 1);
  double top = -1;
  for (int i = 0; i < 6000; ++i) {  // random search over everything, then smaller and smaller steps
    Link k = best;
    if (i < 2000) {
      k.mu[0] = 0.2 + 0.7 * u(rng);
      k.mu[1] = k.mu[0] * (0.1 + 0.6 * u(rng));
      k.p_signal = 0.1 + 0.88 * u(rng);
      k.p_key_basis = 0.5 + 0.49 * u(rng);
    } else {
      const double step = 0.1 * std::exp(-(i - 2000) / 800.0);
      auto move = [&](double v, double lo, double hi) { return std::clamp(v * (1 + step * (2 * u(rng) - 1)), lo, hi); };
      k.mu[0] = move(k.mu[0], 0.05, 0.95);
      k.mu[1] = move(k.mu[1], 0.01, k.mu[0] * 0.95);
      k.p_signal = move(k.p_signal, 0.05, 0.99);
      k.p_key_basis = 1 - move(1 - k.p_key_basis, 0.005, 0.5);
    }
    const double s = score(k);
    if (s > top) top = s, best = k;
  }
  return best;
}

}  // namespace qkd
