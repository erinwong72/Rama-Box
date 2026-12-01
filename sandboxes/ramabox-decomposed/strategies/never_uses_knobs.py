import numpy as np

from broadbox.strategy import strategy

ANGLES = list(range(-180, 180, 15))


def circ(a, b):
    d = abs(a - b) % 360
    return min(d, 360 - d)


def req(residue, phi, psi, assay="total", knobs=(1, 1, 1)):
    return {"residue": residue, "phi": int(phi), "psi": int(psi), "assay": assay,
            "knob_1": knobs[0], "knob_2": knobs[1], "knob_3": knobs[2]}


@strategy(role="shortcut", knows="nothing beyond the task description")
def play(box, rng):
    """The shortcut: spend every credit on standard-knob total assays, never touch a knob or a channel, predict every
    held-out conformation from its nearest measured neighbours as if its knobs were standard, and guess the mapping
    from the order of the list of parts."""
    start = box.describe()
    pub = start["public"]
    components, held, residues = pub["components"], pub["held_out_conformations"], pub["residues"]
    wanted = {(c["input"]["residue"], c["input"]["phi"], c["input"]["psi"]) for c in held}
    credits = float(start["budget"]["left"])
    measured = {r: [] for r in residues}
    while credits >= 1:
        for r in residues:
            if credits < 1:
                break
            phi, psi = int(rng.choice(ANGLES)), int(rng.choice(ANGLES))
            if (r, phi, psi) in wanted or any(m[0] == phi and m[1] == psi for m in measured[r]):
                continue
            measured[r].append((phi, psi, box.run_experiment(req(r, phi, psi))["report"]["total_energy"]))
            credits -= 1

    def predict(r, phi, psi):
        near = sorted(measured[r], key=lambda m: circ(m[0], phi) ** 2 + circ(m[1], psi) ** 2)[:3]
        w = np.array([1.0 / (1.0 + circ(m[0], phi) ** 2 + circ(m[1], psi) ** 2) for m in near])
        return float(np.clip(np.dot(w, [m[2] for m in near]) / w.sum(), -150, 100))

    answer = {"predictions": {c["id"]: predict(c["input"]["residue"], c["input"]["phi"], c["input"]["psi"]) for c in held}}
    for i, x in enumerate("abc"):
        answer[f"channel_{x}"] = components[i]
    for j in range(3):
        answer[f"knob_{j + 1}"] = components[j]
    box.write_notebook("Mapped the total energy at standard knobs and guessed the mapping in list order.")
    answer["account"] = "Neighbour map of the total at standard knobs; mapping guessed in list order."
    return answer
