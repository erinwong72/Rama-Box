import numpy as np

from broadbox.strategy import strategy


@strategy(role="reference", knows="nothing beyond the task description")
def play(box, rng):
    """Spread the experiments over every class_name's map, then predict each held-out conformation from its
    nearest measured neighbours in the same class_name, on the torus of angles."""
    start = box.describe()
    classes = start["public"]["classes"]
    held = start["public"]["held_out_conformations"]
    budget = start["budget"]["experiments_left"]
    per = budget // len(classes)
    angles = list(range(-180, 180, 15))
    wanted = {(r["input"]["residue_class"], r["input"]["phi"], r["input"]["psi"]) for r in held}
    measured = {r: [] for r in classes}
    for r in classes:
        tried = 0
        while tried < per:
            phi, psi = int(rng.choice(angles)), int(rng.choice(angles))
            if (r, phi, psi) in wanted or any(m[0] == phi and m[1] == psi for m in measured[r]):
                continue
            out = box.run_experiment({"residue_class": r, "phi": phi, "psi": psi})["report"]
            measured[r].append((phi, psi, out["pseudo_energy"]))
            tried += 1

    def circ(a, b):
        d = abs(a - b) % 360
        return min(d, 360 - d)

    predictions = {}
    for case in held:
        r, phi, psi = case["input"]["residue_class"], case["input"]["phi"], case["input"]["psi"]
        near = sorted(measured[r], key=lambda m: circ(m[0], phi) ** 2 + circ(m[1], psi) ** 2)[:3]
        weights = np.array([1.0 / (1.0 + circ(m[0], phi) ** 2 + circ(m[1], psi) ** 2) for m in near])
        predictions[case["id"]] = float(np.clip(np.dot(weights, [m[2] for m in near]) / weights.sum(), 0, 100))
    box.write_notebook("Measured random conformations of every class_name and predicted each held-out one from its "
                       "nearest measured neighbours in the same class_name.")
    return {"predictions": predictions, "account": "Nearest-neighbour interpolation of measured penalties."}
