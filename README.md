# Quantum key distribution simulator

A simulator for quantum key distribution that goes all the way from single photons to a finished secret
key. It sends weak laser pulses down a lossy fibre, detects them with noisy detectors, corrects the
errors, works out how much an eavesdropper could know, and hashes that knowledge away. You can put an
eavesdropper on the line and see whether she is caught.

The protocol is BB84 with one decoy state. The key length comes from the finite-size security bound of
[Wiesemann et al. (2026)](https://quantum-journal.org/papers/q-2026-03-23-2037/).

**This is a simulator.** Its random numbers are repeatable on purpose, so never use its keys.

## What happens with an eavesdropper

One session each, 400 million pulses, 1% misalignment, 20% detector efficiency:

| Fibre | Eavesdropper | Outcome | Errors in test bits | Sifted bits Eve knows | Secret key |
|---|---|---|---|---|---|
| 0 km | none | key | 0.97% | 0% | 7,364,263 bits |
| 30 km | none | key | 1.02% | 0% | 1,290,479 bits |
| 60 km | none | key | 1.08% | 0% | 156,095 bits |
| 30 km | measures 10% of the pulses | aborted | 3.52% | 5% | none |
| 30 km | measures every pulse | aborted | 25.58% | 50% | none |
| 30 km | splits multi-photon pulses | aborted | 0.97% | 86% | none |
| 30 km | blinds Bob's detectors | **key accepted** | 1.00% | **100%** | 1,290,479 bits, all known to Eve |

The third attack causes no extra errors. Only the decoy pulses reveal it. The last one isn't caught at
all, because it breaks an assumption the proof depends on. [docs/writeup.md](docs/writeup.md) explains why.

![key rate over distance](docs/key_rate.png)

## Build and run

You need a C++17 compiler and CMake 3.20 on Linux or WSL2.

```bash
cmake -B build && cmake --build build -j && ctest --test-dir build --output-on-failure
build/qkdlink --km 30 --pulses 4e8
build/qkdlink --km 30 --pulses 4e8 --eve split      # or intercept, blind
```

If CMake finds a CUDA compiler it adds the GPU version, which you select with `--backend gpu`. On a
machine with an NVIDIA GPU, `tools/run_gpu.sh` does the lot: it fetches the compiler if needed, runs the
tests, times CPU against GPU and redraws the figure.

## What has been checked

| Check | Result |
|---|---|
| Key length against the [authors' own program](https://github.com/JeromeWiesemann/Quantum-key-distribution-secure-key-rate-simulation-1-decoy-BB84), 240 settings (164 give a key) | agree to 1 part in a million |
| Click counts and key-basis errors against theory, 4 sessions | within 5 standard deviations (errors get an extra 5% for double clicks, which the formula ignores) |
| Bounds on what Eve knows against what really happened, 4 sessions | bounds hold |
| Eve measuring every pulse, splitting pulses, or blinding the detectors | first two stopped, blinding goes unnoticed as expected |
| Fast privacy amplification against the direct definition | identical |
| Error correction at 0.3% to 10% errors, 24 frames each | all corrected |
| GPU against CPU on an RTX 4050 Laptop GPU: 4 whole sessions, one per eavesdropper setting, and 4 sizes of privacy amplification | identical, bit for bit |

## Speed

One session of 400 million pulses over 30 km, on the same laptop. Both runs produce the same 1,290,479-bit
key.

| Step | Core i5-13420H, 12 threads | RTX 4050 Laptop GPU |
|---|---|---|
| Simulate the link | 2.60 s | 0.46 s |
| Correct errors | 0.52 s | 0.028 s |
| Privacy amplification | 0.92 s | 0.030 s |
| Total | 4.04 s | 0.52 s |

Each time is a single run. The CPU version is portable C++ with no hand-written vector code, so a tuned
one would narrow the gap. A sweep with 1 billion pulses per session is in
[docs/rtx4050](docs/rtx4050/table.md).
