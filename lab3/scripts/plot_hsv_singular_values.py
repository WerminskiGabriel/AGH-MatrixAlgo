"""Widmo wartosci osobliwych kanalow H, S, V -> typst/imgs/singular_values_hsv.png

Uruchamiac z katalogu lab3 po `cargo run --release -- --hsv`:
    python3 scripts/plot_hsv_singular_values.py
Dane: results/hsv_results.json.
"""
import json

import matplotlib.pyplot as plt
import numpy as np

with open("results/hsv_results.json") as f:
    data = json.load(f)

series = [
    ("singular_values_h", "Kanał Hue (H)", "#9467bd"),
    ("singular_values_s", "Kanał Saturation (S)", "#ff7f0e"),
    ("singular_values_v", "Kanał Value (V)", "#333333"),
]
TOP = 120

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.0))
for key, label, color in series:
    sv = np.array(data[key]["values"])
    idx = np.arange(1, len(sv) + 1)
    energy = np.cumsum(sv**2) / np.sum(sv**2) * 100.0
    ax1.plot(idx, sv, label=label, color=color, lw=1.8)
    ax2.plot(idx[:TOP], energy[:TOP], label=label, color=color, lw=1.8)

ax1.set_yscale("log")
ax1.axvline(256, color="gray", linestyle=":", label=r"Indeks 256 ($\sigma_{256}$)")
ax1.set_xlabel(r"Indeks wartości osobliwej $i$", fontsize=11)
ax1.set_ylabel(r"Wartość osobliwa $\sigma_i$ (skala log)", fontsize=11)
ax1.set_title(r"Widmo wartości osobliwych kanałów HSV ($512 \times 512$)", fontsize=12, fontweight="bold")
ax1.grid(True, linestyle="--", alpha=0.5)
ax1.legend(loc="upper right", fontsize=9.5)

ax2.axhline(99.0, color="black", linestyle="--", alpha=0.7, label="99% energii widma")
ax2.set_xlabel(r"Liczba składowych $k$", fontsize=11)
ax2.set_ylabel(r"Skumulowana energia widma [%]", fontsize=11)
ax2.set_title(r"Skumulowana energia widma $\sum_{i=1}^k \sigma_i^2 / \|A\|_F^2$", fontsize=12, fontweight="bold")
ax2.grid(True, linestyle="--", alpha=0.5)
ax2.legend(loc="lower right", fontsize=9.5)

fig.tight_layout()
fig.savefig("typst/imgs/singular_values_hsv.png", dpi=200)
print("zapisano typst/imgs/singular_values_hsv.png")
