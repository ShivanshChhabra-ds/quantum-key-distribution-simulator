// qkdlink: simulate one QKD session and print what happened as JSON.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <map>

#include "qkd/pipeline.hpp"

using namespace qkd;

int main(int argc, char** argv) try {
  std::map<std::string, std::string> o = {{"km", "50"}, {"pulses", "1e8"}, {"eve", "none"}, {"fraction", "1"}, {"seed", "1"},
                                          {"backend", "cpu"}, {"misalignment", "0.01"}, {"efficiency", "0.2"}, {"dark", "6e-7"}, {"plan-only", "0"}};
  for (int i = 1; i < argc; i += 2) {
    const std::string k = std::strncmp(argv[i], "--", 2) == 0 ? argv[i] + 2 : "";
    if (!o.count(k) || i + 1 >= argc) {
      std::cerr << "usage: qkdlink [--km 50] [--pulses 1e8] [--eve none|intercept|split|blind] [--fraction 1]\n"
                   "               [--backend cpu|gpu] [--seed 1] [--misalignment 0.01] [--efficiency 0.2] [--dark 6e-7]\n"
                   "               [--plan-only 1]\n";
      return 2;
    }
    o[k] = argv[i + 1];
  }
  const std::map<std::string, Eve> eves = {{"none", Eve::none}, {"intercept", Eve::intercept}, {"split", Eve::split}, {"blind", Eve::blind}};
  Link link;
  link.km = std::stod(o["km"]);
  link.misalignment = std::stod(o["misalignment"]);
  link.detector_efficiency = std::stod(o["efficiency"]);
  link.dark = std::stod(o["dark"]);
  const double pulses = std::stod(o["pulses"]);
  const Security sec;
  link = optimise(link, pulses, sec, 1.4);
  link.eve = eves.at(o["eve"]);
  link.eve_fraction = std::stod(o["fraction"]);
  if (o["plan-only"] == "1") {
    Link honest = link;
    honest.eve = Eve::none;
    std::printf("{\"km\":%g,\"pulses\":%.0f,\"planned_bits\":%.0f}\n", link.km, pulses, plan_length(honest, pulses, sec));
    return 0;
  }
  auto backend = o["backend"] == "gpu" ? make_gpu_backend() : make_cpu_backend();
  const Result r = run(*backend, link, u64(pulses), std::stoull(o["seed"]), sec);
  const double truth_x1 = double(r.tally.v[Tally::truth + 1]), z1 = double(r.tally.v[Tally::truth + 4]);
  std::printf(
      "{\"status\":\"%s\",\"backend\":\"%s\",\"km\":%g,\"pulses\":%llu,\"eve\":\"%s\",\"eve_fraction\":%g,\n"
      " \"mu\":[%.4f,%.4f],\"p_signal\":%.4f,\"p_key_basis\":%.4f,\n"
      " \"sifted\":%zu,\"qber_key\":%.5f,\"qber_test\":%.5f,\n"
      " \"single_photon_bound\":%.0f,\"single_photon_true\":%.0f,\"phase_error_bound\":%.5f,\"phase_error_true\":%.5f,\n"
      " \"frames\":%d,\"failed_frames\":%d,\"layers\":%d,\"leak\":%.0f,\"ec_efficiency\":%.3f,\n"
      " \"eve_knows_sifted\":%llu,\"supported_bits\":%.0f,\"planned_bits\":%.0f,\"key_bits\":%zu,\"bits_per_pulse\":%.4e,\n"
      " \"seconds\":{\"simulate\":%.3f,\"correct\":%.3f,\"amplify\":%.3f}}\n",
      r.status.c_str(), backend->name().c_str(), link.km, (unsigned long long)r.pulses, o["eve"].c_str(), link.eve_fraction,
      link.mu[0], link.mu[1], link.p_signal, link.p_key_basis, r.sifted, r.counts.qber_x(), r.counts.qber_z(),
      r.bounds.single_photon, truth_x1, r.bounds.phase_error, z1 > 0 ? double(r.tally.v[Tally::truth + 3]) / z1 : 0,
      r.frames, r.failed_frames, r.layers, r.leak, r.efficiency, (unsigned long long)r.tally.v[Tally::truth + 2],
      r.bounds.length, r.planned_length, r.key_bits, double(r.key_bits) / double(r.pulses), r.seconds_simulate,
      r.seconds_correct, r.seconds_amplify);
  return 0;
} catch (const std::exception& e) {
  std::cerr << "error: " << e.what() << '\n';
  return 1;
}
