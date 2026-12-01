"""Writes private/variants.json (offsets from the energy grids) and private/<variant>/cases.json."""
import json, os, sys
import numpy as np
sys.path.insert(0, "..")
import sandbox as S
g = np.load("energy_grids.npz")
angles = list(range(-180, 180, 15))
KEYS = list(S.SMILES)
worlds = {
    "known": dict(names={k: k for k in KEYS}, charges=True, mirror=False),
    "blind": dict(names=dict(zip(["F1", "F2", "F3", "F4", "F5"], ["proline", "glycine", "alanine-before-proline", "valine", "alanine"])), charges=True, mirror=False),
    "counterfactual": dict(names=dict(zip(["G1", "G2", "G3", "G4", "G5"], ["valine", "alanine", "proline", "alanine-before-proline", "glycine"])), charges=False, mirror=True),
}
V = {}
for w, d in worlds.items():
    V[w] = {"residues": d["names"], "charges": d["charges"], "mirror": d["mirror"], "noise": 0.3,
            "offsets": {n: float(g[f"{k}|{int(d['charges'])}"].min()) for n, k in d["names"].items()}}
json.dump(V, open("../private/variants.json", "w"), indent=1)
for i, (w, v) in enumerate(V.items()):
    rng = np.random.default_rng(31 + i)
    cases = []
    grid = [(p, q) for p in angles for q in angles]
    for n in v["residues"]:
        for j in rng.choice(len(grid), size=15, replace=False):
            phi, psi = grid[j]
            cases.append({"input": {"residue": n, "phi": phi, "psi": psi}, "truth": round(S.relative_energy(phi, psi, n, v), 3)})
    os.makedirs(f"../private/{w}", exist_ok=True)
    json.dump(cases, open(f"../private/{w}/cases.json", "w"))
    print(w, len(cases), np.mean([c["truth"] for c in cases]))
