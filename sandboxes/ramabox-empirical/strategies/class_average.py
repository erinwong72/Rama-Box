import numpy as np

from broadbox.strategy import strategy


@strategy(role="shortcut", knows="nothing beyond the task description")
def play(box, rng):
    """The shortcut: predict every held-out conformation as its class_name's average measured energy."""
    start = box.describe()
    classes = start["public"]["classes"]
    held = start["public"]["held_out_conformations"]
    budget = start["budget"]["experiments_left"]
    angles = list(range(-180, 180, 15))
    wanted = {(r["input"]["residue_class"], r["input"]["phi"], r["input"]["psi"]) for r in held}
    mean = {}
    for r in classes:
        values = []
        while len(values) < budget // len(classes):
            phi, psi = int(rng.choice(angles)), int(rng.choice(angles))
            if (r, phi, psi) in wanted:
                continue
            values.append(box.run_experiment({"residue_class": r, "phi": phi, "psi": psi})["report"]["pseudo_energy"])
        mean[r] = float(np.mean(values))
    box.write_notebook("Averaged the measured energy of each class_name and predicted that average everywhere.")
    return {"predictions": {c["id"]: mean[c["input"]["residue_class"]] for c in held}, "account": "Class averages."}
