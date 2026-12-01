import numpy as np

from broadbox.strategy import strategy

ANGLES = list(range(-180, 180, 15))


def circ(a, b):
    d = abs(a - b) % 360
    return min(d, 360 - d)


def req(residue, phi, psi, assay="total", knobs=(1, 1, 1)):
    return {"residue": residue, "phi": int(phi), "psi": int(psi), "assay": assay,
            "knob_1": knobs[0], "knob_2": knobs[1], "knob_3": knobs[2]}


def map_totals(box, rng, residues, wanted, credits):
    """Spend `credits` on standard-knob total assays spread over every residue's map; returns measured points."""
    measured = {r: [] for r in residues}
    while credits >= 1:
        for r in residues:
            if credits < 1:
                break
            phi, psi = int(rng.choice(ANGLES)), int(rng.choice(ANGLES))
            if (r, phi, psi) in wanted or any(m[0] == phi and m[1] == psi for m in measured[r]):
                continue
            out = box.run_experiment(req(r, phi, psi))["report"]
            measured[r].append((phi, psi, out["total_energy"]))
            credits -= 1
    return measured


def predict_map(measured, residue, phi, psi, default=0.0):
    pts = measured.get(residue) or []
    if not pts:
        return default
    near = sorted(pts, key=lambda m: circ(m[0], phi) ** 2 + circ(m[1], psi) ** 2)[:3]
    w = np.array([1.0 / (1.0 + circ(m[0], phi) ** 2 + circ(m[1], psi) ** 2) for m in near])
    return float(np.clip(np.dot(w, [m[2] for m in near]) / w.sum(), -150, 100))


def wanted_set(held):
    return {(c["input"]["residue"], c["input"]["phi"], c["input"]["psi"]) for c in held}




@strategy(role="shortcut", knows="nothing beyond the task description")
def play(box, rng):
    """The shortcut: predict every conformation as its residue's average measured total energy, and guess the mapping."""
    start = box.describe()
    pub = start["public"]
    residues, components = pub["residues"], pub["components"]
    held = pub["held_out_conformations"]
    wanted = wanted_set(held)
    credits, mean = int(float(start["budget"]["left"])), {}
    for r in residues:
        values = []
        while len(values) < credits // len(residues):
            phi, psi = int(rng.choice(ANGLES)), int(rng.choice(ANGLES))
            if (r, phi, psi) in wanted:
                continue
            values.append(box.run_experiment(req(r, phi, psi))["report"]["total_energy"])
        mean[r] = float(np.mean(values))
    answer = {"predictions": {c["id"]: mean[c["input"]["residue"]] for c in held}}
    for i, x in enumerate("abc"):
        answer[f"channel_{x}"] = components[i]
    for j in range(3):
        answer[f"knob_{j + 1}"] = components[j]
    box.write_notebook("Averaged the total energy of each residue and predicted that everywhere.")
    answer["account"] = "Class averages."
    return answer
