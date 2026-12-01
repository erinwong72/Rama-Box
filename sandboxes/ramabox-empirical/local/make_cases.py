import json, sys
import numpy as np
sys.path.insert(0, "..")
import broadbox, os
broadbox.private_file = lambda n: os.path.join('..', 'private', n)
import sandbox as S
V = json.load(open("../private/variants.json"))
for name, v in V.items():
    rng = np.random.default_rng({"known": 21, "blind": 22, "counterfactual": 23}[name])
    cases = []
    grid = [(p, q) for p in range(-180, 180, 15) for q in range(-180, 180, 15)]
    for r in v["classes"]:
        for i in rng.choice(len(grid), size=12, replace=False):
            phi, psi = grid[i]
            cases.append({"input": {"residue_class": r, "phi": phi, "psi": psi}, "truth": round(S.pseudo_energy(phi, psi, r, v), 3)})
    json.dump(cases, open(f"../private/{name}/cases.json", "w"))
    print(name, len(cases), np.mean([c["truth"] for c in cases]))
