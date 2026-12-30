// Usage: test_core <test> [reference_rates.csv]
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>

#include "qkd/pipeline.hpp"

using namespace qkd;

#define CHECK(cond)                                                         \
  do {                                                                      \
    if (!(cond)) {                                                          \
      std::cerr << __FILE__ << ':' << __LINE__ << ": failed: " #cond "\n";  \
      std::exit(1);                                                         \
    }                                                                       \
  } while (0)

std::vector<u64> random_bits(std::size_t n, u64 seed) { return toeplitz_seed(n, seed); }
int bit(const std::vector<u64>& v, std::size_t i) { return int(v[i / 64] >> (i % 64)) & 1; }

void test_random() {  // known answer from the Random123 distribution
  const Words4 zero = philox(0, 0, 0);
  CHECK(zero.w[0] == 0x6627e8d5 && zero.w[1] == 0xe169c58d && zero.w[2] == 0xbc57ac4c && zero.w[3] == 0x9b00dbd8);
}

void test_hashing() {
  std::mt19937_64 rng(3);
  for (int i = 0; i < 1000000; ++i) {
    u64 a = rng() % kP, b = rng() % kP;
    if (i < 64) a = kP - 1 - u64(i % 8), b = kP - 1 - u64(i / 8);
    CHECK(mul_p(a, b) == u64(static_cast<unsigned __int128>(a) * b % kP));
    CHECK(add_p(a, b) == u64((static_cast<unsigned __int128>(a) + b) % kP));
    CHECK(sub_p(a, b) == u64((static_cast<unsigned __int128>(a) + kP - b) % kP));
  }
  auto cpu = make_cpu_backend();
  for (auto [n, l] : {std::pair<std::size_t, std::size_t>{1, 1}, {9, 8}, {64, 64}, {100, 37}, {1000, 999}, {5000, 1200}, {40000, 3000}}) {
    const auto x = random_bits(n, n), t = random_bits(n + l - 1, l + 7);
    const auto y = cpu->toeplitz(x, n, t, l);
    for (std::size_t i = 0; i < l; ++i) {  // straight from the definition
      int want = 0;
      for (std::size_t j = 0; j < n; ++j) want ^= bit(t, i + n - 1 - j) & bit(x, j);
      CHECK(bit(y, i) == want);
    }
  }
  auto a = random_bits(100000, 1);
  const auto f = fingerprint(a.data(), 100000, 5);
  a[700] ^= 1;
  CHECK(!(fingerprint(a.data(), 100000, 5) == f));
}

void test_ldpc() {
  std::mt19937_64 rng(11);
  for (double p : {0.003, 0.01, 0.03, 0.06, 0.10}) {
    const int layers = layers_for(p + std::sqrt(p / kFrame));
    CHECK(layers > 0);
    const Code code = make_code(layers);
    std::bernoulli_distribution flip(p);
    int good = 0;
    const int frames = 24, zeros = 1000;
    for (int f = 0; f < frames; ++f) {
      auto alice = random_bits(kFrame, rng());
      for (int i = kFrame - zeros; i < kFrame; ++i) alice[i / 64] &= ~(u64(1) << (i % 64));
      auto bob = alice;
      for (int i = 0; i < kFrame - zeros; ++i) {
        if (flip(rng)) bob[i / 64] ^= u64(1) << (i % 64);
      }
      const auto s = syndrome(code, alice.data());
      for (int r = 0; r < code.syndrome_bits(); r += 777) {  // compare with the slow definition
        int parity = 0;
        for (int e = code.first[r / kZ]; e < code.first[r / kZ + 1]; ++e) parity ^= bit(alice, std::size_t(bit_index(code.edges[e], r % kZ)));
        CHECK(parity == bit(s, std::size_t(r)));
      }
      good += decode(code, s.data(), bob.data(), p, zeros).ok && bob == alice;
    }
    std::cout << "error rate " << p << ": " << good << " of " << frames << " frames corrected, efficiency "
              << double(layers) / kColumns / binary_entropy(p) << '\n';
    CHECK(good >= frames - 3);
  }
}

void test_rates(const char* path) {
  std::ifstream in(path);
  std::string line;
  std::getline(in, line);
  int rows = 0;
  while (std::getline(in, line)) {
    for (char& ch : line) ch = ch == ',' ? ' ' : ch;
    std::istringstream s(line);
    double pulses, want;
    Link k;
    CHECK(s >> k.km >> pulses >> k.mu[0] >> k.mu[1] >> k.p_signal >> k.p_key_basis >> want);
    const Security sec;
    const Counts c = expected_counts(k, pulses);
    const double leak = 1.16 * c.total_x() * binary_entropy(c.qber_x()) + std::log2(2 / sec.correct);
    const double got = secret_length(c, k, sec, leak).length;
    if (std::abs(got - want) > 1e-6 * std::max(1.0, want)) std::cerr << line << " got " << got << '\n';
    CHECK(std::abs(got - want) <= 1e-6 * std::max(1.0, want));
    ++rows;
  }
  CHECK(rows == 240);
  std::cout << rows << " key lengths agree with the authors' program\n";
}

Link test_link(double km, double pulses) {
  Link k;
  k.km = km;
  return optimise(k, pulses, {}, 1.4);
}

void test_simulation() {
  auto cpu = make_cpu_backend();
  const double pulses = 6.4e7;
  const Link k = test_link(10, pulses);
  const Counts want = expected_counts(k, pulses);
  // Clicks must match theory. The formula ignores double clicks, a second-order effect on the errors.
  for (u64 seed = 1; seed <= 4; ++seed) {
    const Result r = run(*cpu, k, u64(pulses), seed);
    CHECK(r.status == "key" && r.alice_key == r.bob_key && r.key_bits > 0);
    for (int i = 0; i < 2; ++i) {
      CHECK(std::abs(r.counts.n_x[i] - want.n_x[i]) < 5 * std::sqrt(want.n_x[i]));
      CHECK(std::abs(r.counts.n_z[i] - want.n_z[i]) < 5 * std::sqrt(want.n_z[i]));
      CHECK(std::abs(r.counts.c_x[i] - want.c_x[i]) < 5 * std::sqrt(want.c_x[i]) + 0.05 * want.c_x[i]);
    }
    // The bounds must hold for what really happened, which only the simulator can see.
    CHECK(r.bounds.single_photon <= double(r.tally.v[Tally::truth + 1]));
    CHECK(r.bounds.phase_error >= double(r.tally.v[Tally::truth + 3]) / double(r.tally.v[Tally::truth + 4]));
  }
}

void test_eve() {
  auto cpu = make_cpu_backend();
  const u64 pulses = 64000000;
  Link k = test_link(25, double(pulses));
  auto attack = [&](Eve e, double fraction = 1) {
    k.eve = e;
    k.eve_fraction = fraction;
    return run(*cpu, k, pulses, 5);
  };
  const Result honest = attack(Eve::none);
  CHECK(honest.status == "key" && honest.tally.v[Tally::truth + 2] == 0);
  // Measuring every pulse in a random basis gives 25% errors on top of the usual 1%.
  const Result ir = attack(Eve::intercept);
  CHECK(ir.status != "key" && std::abs(ir.counts.qber_z() - 0.255) < 0.01);
  // Splitting leaves the error rate and the signal rate alone. Only the decoy pulses give it away.
  const Result pns = attack(Eve::split);
  CHECK(pns.status != "key" && std::abs(pns.counts.qber_z() - honest.counts.qber_z()) < 0.003);
  CHECK(std::abs(pns.counts.n_x[0] / honest.counts.n_x[0] - 1) < 0.02);
  CHECK(pns.counts.n_x[1] / honest.counts.n_x[1] < 0.9);
  CHECK(pns.bounds.single_photon <= double(pns.tally.v[Tally::truth + 1]));
  // Blinding breaks the proof's assumption about Bob's detectors, so a key is expected here.
  const Result blind = attack(Eve::blind);
  CHECK(blind.status == "key" && blind.tally.v[Tally::truth + 2] == blind.sifted);
}

int main(int argc, char** argv) {
  const std::string t = argc > 1 ? argv[1] : "";
  if (t == "random") test_random();
  else if (t == "hashing") test_hashing();
  else if (t == "ldpc") test_ldpc();
  else if (t == "rates" && argc > 2) test_rates(argv[2]);
  else if (t == "simulation") test_simulation();
  else if (t == "eve") test_eve();
  else return 2;
  std::cout << t << " passed\n";
}
