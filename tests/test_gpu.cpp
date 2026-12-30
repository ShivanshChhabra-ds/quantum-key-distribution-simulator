// The GPU must reproduce the CPU bit for bit.
#include <iostream>

#include "qkd/pipeline.hpp"

using namespace qkd;

int main() {
  std::unique_ptr<Backend> gpu;
  try {
    gpu = make_gpu_backend();
  } catch (const std::exception& e) {
    std::cout << "skipping: " << e.what() << '\n';
    return 77;
  }
  auto cpu = make_cpu_backend();
  int bad = 0;
  auto expect = [&](bool ok, const std::string& what) {
    std::cout << (ok ? "ok      " : "FAILED  ") << what << '\n';
    bad += !ok;
  };
  const Security sec;
  for (Eve e : {Eve::none, Eve::intercept, Eve::split, Eve::blind}) {
    Link k;
    k.km = 25;
    k = optimise(k, 6.4e7, sec, 1.4);
    k.eve = e;
    k.eve_fraction = 0.05;
    const Result a = run(*cpu, k, 64000000, 9, sec), b = run(*gpu, k, 64000000, 9, sec);
    bool same = a.status == b.status && a.sifted == b.sifted && a.leak == b.leak && a.failed_frames == b.failed_frames &&
                a.alice_key == b.alice_key && a.bob_key == b.bob_key && a.bounds.length == b.bounds.length;
    for (int i = 0; i < Tally::size; ++i) same = same && a.tally.v[i] == b.tally.v[i];
    expect(same, "whole session, eavesdropper " + std::to_string(int(e)) + ": " + a.status);
  }
  for (auto [n, l] : {std::pair<std::size_t, std::size_t>{9, 8}, {5000, 1200}, {70000, 70000}, {3000000, 1000000}}) {
    const auto x = toeplitz_seed(n, 1), t = toeplitz_seed(n + l - 1, 2);
    expect(cpu->toeplitz(x, n, t, l) == gpu->toeplitz(x, n, t, l), "privacy amplification " + std::to_string(n) + " to " + std::to_string(l));
  }
  return bad != 0;
}
