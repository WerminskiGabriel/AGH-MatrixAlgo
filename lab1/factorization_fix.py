import numpy as np

old = dict(np.load("alphatensor/factorizations_r.npz", allow_pickle=True))

new = {}
for key, (u, v, w) in old.items():
    n = key.replace(",", "_")
    new[f"{n}_u"] = np.asarray(u, dtype=np.float64)
    new[f"{n}_v"] = np.asarray(v, dtype=np.float64)
    new[f"{n}_w"] = np.asarray(w, dtype=np.float64)

np.savez_compressed("alphatensor/factorizations_plain.npz", **new)