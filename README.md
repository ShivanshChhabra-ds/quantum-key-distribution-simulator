# qkd-link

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

You need a C++17 compiler on Linux or WSL2.

```bash
g++ -std=c++17 -O3 -march=native -Iinclude -Isrc \
    src/{ldpc,link,keyrate,hashing,cpu_backend,pipeline,main}.cpp -pthread -o qkdlink
./qkdlink --km 30 --pulses 4e8
./qkdlink --km 30 --pulses 4e8 --eve split      # or intercept, blind
```

With the CUDA toolkit installed, add the GPU version and pass `--backend gpu`:

```bash
nvcc -std=c++17 -O3 -DQKD_WITH_CUDA -Iinclude -Isrc \
    src/{ldpc,link,keyrate,hashing,cpu_backend,pipeline,main}.cpp src/gpu_backend.cu -o qkdlink
```

`tools/sweep.py` makes the table and figure above. It needs matplotlib.

## Status

| | |
|---|---|
| CPU version | runs, and gave the results above |
| GPU version | compiles, **not run on a GPU yet** |
| Automated tests | **not written yet** |
| Key-length formula checked against the authors' own program | **not done yet** |
