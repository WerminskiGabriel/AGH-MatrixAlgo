"""Analiza wariantu HSV i porownanie z RGB (pomocnicza do sprawozdania).

Uruchamiac z katalogu lab3 po `cargo run --release -- --hsv` (trwa kilka minut):
    python3 scripts/hsv_analysis.py

Skrypt powtarza w NumPy kompresje drzewiasta z Rusta (z cache'em rozkladow SVD
blokow), sprawdza zgodnosc z results/hsv_results.json, a nastepnie:
  1. mierzy, ile bledu wnosi kazdy z kanalow H, S, V (w tym skutki
     cyklicznosci barwy w blokach 2x2),
  2. przeszukuje parametry (r, mnozniki sigma_256) dla HSV i RGB; z tego
     przeszukania pochodza konfiguracje Opt 1 i Opt 2 obu wariantow.
"""
import itertools
import json

import numpy as np
from PIL import Image

N = 512
RANKS = [1, 2, 4, 8]
MULTIPLIERS = [0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 12, 20]
MIN_PSNR = 32.0


def rgb_to_hsv(a):
    r, g, b = a[..., 0], a[..., 1], a[..., 2]
    mx = a.max(-1)
    chroma = mx - a.min(-1)
    safe = np.where(chroma == 0, 1, chroma)
    sector = np.where(
        chroma == 0, 0,
        np.where(mx == r, ((g - b) / safe) % 6,
                 np.where(mx == g, (b - r) / safe + 2, (r - g) / safe + 4)))
    sat = np.where(mx == 0, 0, chroma / np.where(mx == 0, 1, mx))
    return np.stack([sector / 6 * 255, sat * 255, mx], -1)


def hsv_to_rgb(a):
    sector = np.mod(a[..., 0], 255) / 255 * 6
    s = np.clip(a[..., 1], 0, 255) / 255
    v = np.clip(a[..., 2], 0, 255)
    c = v * s
    x = c * (1 - np.abs(np.mod(sector, 2) - 1))
    z = np.zeros_like(c)
    i = np.minimum(sector.astype(int), 5)
    r = np.choose(i, [c, x, z, z, x, c])
    g = np.choose(i, [x, c, c, x, z, z])
    b = np.choose(i, [z, z, x, c, c, x])
    return np.stack([r, g, b], -1) + (v - c)[..., None]


class Channel:
    def __init__(self, matrix):
        self.a = matrix
        self.cache = {}
        self.sigma = np.linalg.svd(matrix, compute_uv=False)

    def block_svd(self, key):
        if key not in self.cache:
            t0, t1, s0, s1 = key
            block = self.a[t0:t1, s0:s1]
            zero = np.abs(block).max() < 1e-12
            self.cache[key] = None if zero else np.linalg.svd(block, full_matrices=False)
        return self.cache[key]

    def compress(self, r, delta):
        """Zwraca (macierz po dekompresji, liczba zapisanych liczb)."""
        rec = np.zeros_like(self.a)
        stored = 0
        stack = [(0, N, 0, N)]
        while stack:
            t0, t1, s0, s1 = key = stack.pop()
            m, n = t1 - t0, s1 - s0
            svd = self.block_svd(key)
            if svd is None:
                continue
            u, s, vt = svd
            if min(m, n) <= r or s[r] < delta or m <= 2 or n <= 2:
                if s[0] < min(delta, 1e-12):
                    continue
                k = min(r, m, n)
                rec[t0:t1, s0:s1] = (u[:, :k] * s[:k]) @ vt[:k]
                stored += k * (m + n) + k
            else:
                tm, sm = t0 + m // 2, s0 + n // 2
                stack += [(t0, tm, s0, sm), (t0, tm, sm, s1), (tm, t1, s0, sm), (tm, t1, sm, s1)]
        return rec, stored


def psnr(a, b):
    mse = ((a - b) ** 2).mean()
    return 99.0 if mse < 1e-15 else 10 * np.log10(255.0**2 / mse)


rgb = np.array(Image.open("assets/input_512.png").convert("RGB"), dtype=np.float64)
hsv = rgb_to_hsv(rgb)
channels = {
    "rgb": [Channel(rgb[..., i]) for i in range(3)],
    "hsv": [Channel(hsv[..., i]) for i in range(3)],
}
with open("results/hsv_results.json") as f:
    rust_cases = {c["name"]: c for c in json.load(f)["cases"]}


def compress_hsv(r, mults):
    parts = [c.compress(r, m * c.sigma[255]) for c, m in zip(channels["hsv"], mults)]
    rec = np.stack([p[0] for p in parts], -1)
    return rec, 3 * N * N / sum(p[1] for p in parts)


SELECTED = [("case3", 1, [1] * 3), ("case6", 4, [1] * 3),
            ("opt1", 2, [0.75] * 3), ("opt2", 2, [0.5, 4, 2])]

print("--- zgodnosc z Rustem i blad przy kompresji tylko jednego kanalu (PSNR RGB)")
for name, r, mults in SELECTED:
    rec, cr = compress_hsv(r, mults)
    ref = rust_cases[name]
    single = []
    for i, label in enumerate("HSV"):
        mixed = hsv.copy()
        mixed[..., i] = rec[..., i]
        single.append(f"tylko {label}: {psnr(rgb, hsv_to_rgb(mixed)):.2f}")
    print(f"{name}: NumPy CR={cr:.4f} PSNR={psnr(rgb, hsv_to_rgb(rec)):.2f} | "
          f"Rust CR={ref['compression_ratio']:.4f} PSNR={ref['psnr_rgb']:.2f} | " + ", ".join(single))

print("\n--- parametry RGB Opt 1 (wspolny mnoznik) przeniesione na HSV")
rec, cr = compress_hsv(4, [4] * 3)
print(f"r=4 m=4: CR={cr:.2f} PSNR={psnr(rgb, hsv_to_rgb(rec)):.2f}")

print("\n--- case2: bloki 2x2 z przeskokiem H (rozrzut wartosci > pol zakresu)")
hue = channels["hsv"][0]
mixed = hsv.copy()
mixed[..., 0] = hue.compress(1, hue.sigma[511])[0]
error = ((hsv_to_rgb(mixed) - rgb) ** 2).sum(-1)
blocks = hsv[..., 0].reshape(N // 2, 2, N // 2, 2)
jump = (blocks.max(axis=(1, 3)) - blocks.min(axis=(1, 3))) > 127.5
jump = np.repeat(np.repeat(jump, 2, axis=0), 2, axis=1)
print(f"udzial pikseli: {100 * jump.mean():.1f}%, udzial w bledzie od H: {100 * error[jump].sum() / error.sum():.1f}%")

parts = {
    space: {r: [[c.compress(r, m * c.sigma[255]) for m in MULTIPLIERS] for c in chs] for r in RANKS}
    for space, chs in channels.items()
}


def evaluate(space, r, idx):
    chosen = [parts[space][r][c][idx[c]] for c in range(3)]
    rec = np.stack([p[0] for p in chosen], -1)
    image = hsv_to_rgb(rec) if space == "hsv" else rec
    cr = 3 * N * N / sum(p[1] for p in chosen)
    return cr, psnr(rgb, image), r, tuple(MULTIPLIERS[i] for i in idx)


common = {
    space: [evaluate(space, r, (i, i, i)) for r in RANKS for i in range(len(MULTIPLIERS))]
    for space in channels
}
per_channel = {
    space: [
        evaluate(space, r, idx)
        for r in RANKS
        for idx in itertools.product(range(len(MULTIPLIERS)), repeat=3)
    ]
    for space in channels
}

print(f"\n--- najwyzszy CR przy PSNR >= {MIN_PSNR} dB")
for label, points in [("RGB, wspolny mnoznik", common["rgb"]),
                      ("HSV, wspolny mnoznik", common["hsv"]),
                      ("RGB, osobne mnozniki", per_channel["rgb"]),
                      ("HSV, osobne mnozniki", per_channel["hsv"])]:
    cr, quality, r, mults = max(p for p in points if p[1] >= MIN_PSNR)
    print(f"{label:<22} r={r} m={mults} CR={cr:.2f} PSNR={quality:.2f}")

print("\n--- najlepszy PSNR przy CR >= x (wspolny mnoznik)")
print("CR >=    RGB     HSV")
for limit in [2, 3, 4, 5, 7, 10, 20]:
    best = [max(p[1] for p in common[s] if p[0] >= limit) for s in ("rgb", "hsv")]
    print(f"{limit:<6} {best[0]:6.2f}  {best[1]:6.2f}")
