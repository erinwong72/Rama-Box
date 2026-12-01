"""Writes private/<variant>/cases.json: the held-out conformations and their noise-free true penalties."""
import json, sys, types
import numpy as np
sys.path.insert(0, "..")
import sandbox as S
variants = json.load(open("../private/variants.json"))
for name, v in variants.items():
    rng = np.random.default_rng({"known": 11, "blind": 12, "counterfactual": 13}[name])
    cases = []
    for r in v["roles"]:
        grid = [(p, q) for p in range(-180, 180, 15) for q in range(-180, 180, 15)]
        for i in rng.choice(len(grid), size=24, replace=False):
            phi, psi = grid[i]
            cases.append({"input": {"residue": r, "phi": phi, "psi": psi},
                          "truth": round(S.clash(phi, psi, r, v)[0], 3)})
    json.dump(cases, open(f"../private/{name}/cases.json", "w"), indent=0)
    print(name, len(cases), np.mean([c["truth"] for c in cases]))
