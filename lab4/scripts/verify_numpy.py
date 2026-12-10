"""Weryfikacja obliczen Rusta w NumPy -> results/numpy_compare.csv

Uruchamiac z katalogu lab4 po `cargo run --release`:
    python3 scripts/verify_numpy.py

Z results/verify wczytywana jest macierz A (niezerowe elementy), wektor x, wynik
mnozenia H x oraz macierz H^2 (po dekompresji) obliczone w Ruscie. NumPy liczy
niezaleznie A x oraz A @ A i porownuje wyniki z Rustem:
  - sum_i (A x - H x)_i^2,
  - ||A^2 - H^2||_F^2 oraz blad wzgledny.
"""
import csv

import numpy as np

KS = [2, 3, 4]
DIR = "results/verify"


def load_coo(path, size):
    data = np.loadtxt(path, delimiter=",")
    a = np.zeros((size, size))
    a[data[:, 0].astype(int), data[:, 1].astype(int)] = data[:, 2]
    return a


rows = []
for k in KS:
    n = 2 ** (3 * k)
    a = load_coo(f"{DIR}/k{k}_A.csv", n)
    h2 = load_coo(f"{DIR}/k{k}_H2.csv", n)
    x = np.loadtxt(f"{DIR}/k{k}_x.csv")
    hx = np.loadtxt(f"{DIR}/k{k}_Hx.csv")

    ax = a @ x
    a2 = a @ a
    err_mv = float(np.sum((ax - hx) ** 2))
    err_mm = float(np.sum((a2 - h2) ** 2))
    rel_mm = float(np.linalg.norm(a2 - h2) / np.linalg.norm(a2))
    rows.append((k, n, np.count_nonzero(a), err_mv, err_mm, rel_mm))

print(f"{'k':>2} {'N':>6} {'nnz':>8} {'sum (Ax-Hx)^2':>16} {'||A^2-H^2||_F^2':>17} {'wzgl.':>10}")
for r in rows:
    print(f"{r[0]:>2} {r[1]:>6} {r[2]:>8} {r[3]:>16.3e} {r[4]:>17.3e} {r[5]:>10.2e}")

with open("results/numpy_compare.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["k", "n", "nnz", "matvec_err_sq", "mult_err_fro_sq", "mult_err_rel"])
    for r in rows:
        w.writerow([r[0], r[1], r[2], f"{r[3]:.6e}", f"{r[4]:.6e}", f"{r[5]:.6e}"])
print("zapisano results/numpy_compare.csv")
