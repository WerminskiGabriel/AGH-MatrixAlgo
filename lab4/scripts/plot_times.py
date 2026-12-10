"""Wykresy czasu mnozenia i dopasowanie alpha * N^beta
-> typst/imgs/matvec_time.png, typst/imgs/mult_time.png, results/fits.csv

Uruchamiac z katalogu lab4 po `cargo run --release`:  python3 scripts/plot_times.py
Dane: results/results.json.
"""
import csv
import json

import matplotlib.pyplot as plt
import numpy as np

with open("results/results.json") as f:
    cases = json.load(f)["cases"]

N = np.array([c["n"] for c in cases], dtype=float)


def fit(t):
    """Regresja liniowa w skali log-log: log t = log alpha + beta log N."""
    beta, log_alpha = np.polyfit(np.log(N), np.log(t), 1)
    return np.exp(log_alpha), beta


def plot(series, ylabel, title, unit, out):
    fig, ax = plt.subplots(figsize=(8.5, 5.4))
    fits = {}
    grid = np.geomspace(N.min() * 0.9, N.max() * 1.1, 100)
    for label, t, color, marker in series:
        alpha, beta = fit(t)
        fits[label] = (alpha, beta)
        ax.plot(N, t, marker=marker, color=color, lw=0, ms=9, label=f"{label} (pomiar)")
        ax.plot(grid, alpha * grid**beta, color=color, ls="--", lw=1.6,
                label=rf"{label}: ${alpha:.2e}\,N^{{{beta:.2f}}}$ {unit}")
    ax.set_xscale("log", base=8)
    ax.set_yscale("log")
    ax.set_xticks(N)
    ax.get_xaxis().set_major_formatter(plt.ScalarFormatter())
    ax.minorticks_off()
    ax.set_xlabel(r"Rozmiar macierzy $N = 2^{3k}$", fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.set_title(title, fontsize=13, fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.legend(fontsize=9.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return fits


mv_h = np.array([c["matvec_hmat_time_us"] for c in cases])
mv_d = np.array([c["matvec_dense_time_us"] for c in cases])
mm_h = np.array([c["mult_hmat_time_s"] for c in cases])
mm_d = np.array([c["mult_dense_time_s"] for c in cases])
comp = np.array([c["compress_time_s"] for c in cases])

fits = {}
fits["matvec"] = plot(
    [("H-macierz", mv_h, "#1f77b4", "o"), ("macierz gęsta", mv_d, "#d62728", "s")],
    r"Czas mnożenia przez wektor [$\mu$s]",
    r"Czas mnożenia macierzy przez wektor", r"$\mu$s", "typst/imgs/matvec_time.png")
fits["mult"] = plot(
    [("H-macierz $\\cdot$ H-macierz", mm_h, "#1f77b4", "o"), ("macierz gęsta", mm_d, "#d62728", "s")],
    "Czas mnożenia macierzy przez siebie [s]",
    "Czas mnożenia macierzy przez samą siebie", "s", "typst/imgs/mult_time.png")
alpha, beta = fit(comp)
fits["compress"] = {"kompresja": (alpha, beta)}

with open("results/fits.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["operation", "series", "alpha", "beta"])
    for op, d in fits.items():
        for label, (a, b) in d.items():
            w.writerow([op, label.replace("$\\cdot$", "x"), f"{a:.6e}", f"{b:.4f}"])
            print(f"{op:9s} {label:32s} alpha = {a:.3e}  beta = {b:.3f}")
print("zapisano typst/imgs/matvec_time.png, typst/imgs/mult_time.png, results/fits.csv")
