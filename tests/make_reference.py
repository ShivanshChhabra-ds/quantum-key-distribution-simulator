"""Write tests/vectors/reference_rates.csv with the program published by the authors of arXiv:2405.16578.
Usage: make_reference.py <clone of JeromeWiesemann/Quantum-key-distribution-secure-key-rate-simulation-1-decoy-BB84>"""
import csv
import itertools
import pathlib
import sys

sys.path.insert(0, sys.argv[1])
from qkdsimulator import QKDSimulator  # noqa: E402

out = pathlib.Path(__file__).resolve().parent / "vectors" / "reference_rates.csv"
rows = []
for km, n, (m1, m2), p1, px in itertools.product((0, 25, 50, 100, 150), (1e8, 1e9, 1e10, 1e12),
                                                 ((0.5, 0.15), (0.6, 0.2), (0.4, 0.1)), (0.7, 0.9), (0.7, 0.9)):
    sim = QKDSimulator()
    p = sim.qkd_parameters
    p.mu_1, p.mu_2, p.P_mu_1, p.P_mu_2 = m1, m2, p1, 1 - p1
    p.P_X_alice = p.P_X_bob = px
    p.P_Z_alice = p.P_Z_bob = 1 - px
    p.N_alice, p.eta_bob, p.P_err, p.DCR = n, 0.2, 0.01, 6e-7 * p.R_0
    p.set_channel_length(km)
    rows.append([km, n, m1, m2, p1, px, repr(float(sim.calculate_skr() * n / p.R_0))])
with out.open("w", newline="") as f:
    csv.writer(f).writerows([["km", "pulses", "mu1", "mu2", "p1", "px", "secret_bits"], *rows])
print(len(rows), "rows,", sum(float(r[-1]) > 0 for r in rows), "with a key")
