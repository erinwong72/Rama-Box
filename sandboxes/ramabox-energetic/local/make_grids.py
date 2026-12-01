"""Computes the true energy grids (24 x 24 per residue, with and without charges) and the offsets, cases and variants."""
import json, sys
import numpy as np
sys.path.insert(0, "..")
import sandbox as S
angles = list(range(-180, 180, 15))
grids = {}
for charges in (True, False):
    for key in S.SMILES:
        grids[f"{key}|{int(charges)}"] = np.array([[S.energy(p, q, key, charges) for p in angles] for q in angles])  # [psi][phi]
        print(key, charges, grids[f"{key}|{int(charges)}"].min(), grids[f"{key}|{int(charges)}"].max(), flush=True)
np.savez("energy_grids.npz", **grids)
