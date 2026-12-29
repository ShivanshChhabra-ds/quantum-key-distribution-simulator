"""Simulate sessions over distance, with and without eavesdroppers, and draw the result.
Usage: sweep.py <qkdlink binary> <output folder> [pulses per session] [cpu|gpu]"""
import json
import pathlib
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

exe, out = sys.argv[1], pathlib.Path(sys.argv[2])
pulses = sys.argv[3] if len(sys.argv) > 3 else "4e8"
backend = sys.argv[4] if len(sys.argv) > 4 else "cpu"
out.mkdir(parents=True, exist_ok=True)
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"


def link(**kw):
    args = [exe, "--pulses", pulses, "--backend", backend]
    for k, v in kw.items():
        args += ["--" + k.replace("_", "-"), str(v)]
    return json.loads(subprocess.run(args, check=True, capture_output=True, text=True).stdout)


runs = [link(km=km) for km in (0, 15, 30, 45, 60)]
curve = [link(km=km, plan_only=1) for km in range(0, 91, 3)]
attacks = [link(km=30, eve=e, fraction=f) for e, f in (("intercept", 0.1), ("intercept", 1), ("split", 1), ("blind", 1))]
(out / "runs.json").write_text(json.dumps({"runs": runs, "curve": curve, "attacks": attacks}, indent=1))

fig, ax = plt.subplots(figsize=(7, 4.2))
ax.grid(True, color=GRID, linewidth=0.8)
ax.set_axisbelow(True)
ax.tick_params(colors=MUTED, length=0)
for s in ax.spines.values():
    s.set_visible(False)
pts = [(c["km"], c["planned_bits"] / c["pulses"]) for c in curve if c["planned_bits"] > 0]
ax.plot(*zip(*pts), color="#257de0", linewidth=2, label="planned from the security bound")
done = [(r["km"], r["key_bits"] / r["pulses"]) for r in runs if r["status"] == "key"]
if done:
    ax.plot(*zip(*done), "o", color="#f47230", markersize=9, markeredgecolor="white", label="simulated sessions that made a key")
ax.set_yscale("log")
ax.minorticks_off()
ax.set_xlabel("fibre length (km)", color=MUTED)
ax.set_ylabel("secret bits per pulse sent", color=MUTED)
ax.set_title(f"Key rate over distance, {float(pulses):.0e} pulses per session", loc="left", color=INK, fontsize=11)
ax.legend(frameon=False, labelcolor=INK)
fig.tight_layout()
fig.savefig(out / "key_rate.png", dpi=160)

print("| km | eavesdropper | result | errors in test bits | Eve knows, of the sifted bits | secret key bits |\n|---|---|---|---|---|---|")
for r in runs + attacks:
    eve = r["eve"] + (f" ({r['eve_fraction']:.0%})" if r["eve"] == "intercept" else "")
    knows = r["eve_knows_sifted"] / r["sifted"] if r["sifted"] else 0
    print(f"| {r['km']:g} | {eve} | {r['status']} | {r['qber_test']:.2%} | {knows:.0%} | {r['key_bits']:,} |")
