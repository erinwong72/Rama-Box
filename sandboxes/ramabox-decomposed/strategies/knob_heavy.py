import numpy as np

from broadbox.strategy import strategy

ANGLES = list(range(-180, 180, 15))
KNOBS = [0, 0.5, 1, 1.5, 2]


def circ(a, b):
    d = abs(a - b) % 360
    return min(d, 360 - d)


@strategy(role="shortcut", knows="nothing beyond the task description")
def play(box, rng):
    """The shortcut: spend every credit on total assays at random knob settings, so the knobs are used a lot and the
    angle map is sampled thinly; predict each held-out conformation from its nearest measured neighbours in angle
    and knob settings; guess the mapping from the order of the list."""
    start = box.describe()
    pub = start["public"]
    components, held, residues = pub["components"], pub["held_out_conformations"], pub["residues"]
    credits = float(start["budget"]["left"])
    wanted = {tuple(c["input"][k] for k in ("residue", "phi", "psi", "knob_1", "knob_2", "knob_3")) for c in held}
    measured = {r: [] for r in residues}
    while credits >= 2:
        for r in residues:
            if credits < 2:
                break
            phi, psi = int(rng.choice(ANGLES)), int(rng.choice(ANGLES))
            k = [float(rng.choice(KNOBS)) for _ in range(3)]
            k = [int(x) if x == int(x) else x for x in k]
            if (r, phi, psi, k[0], k[1], k[2]) in wanted:
                continue
            request = {"residue": r, "phi": phi, "psi": psi, "assay": "total", "knob_1": k[0], "knob_2": k[1], "knob_3": k[2]}
            out = box.run_experiment(request)["report"]
            measured[r].append((phi, psi, k, out["total_energy"]))
            credits -= 1 + (0 if k == [1, 1, 1] else 1)

    def dist(m, phi, psi, k):
        return circ(m[0], phi) ** 2 + circ(m[1], psi) ** 2 + 400.0 * sum((a - b) ** 2 for a, b in zip(m[2], k))

    def predict(c):
        i = c["input"]
        k = [i["knob_1"], i["knob_2"], i["knob_3"]]
        near = sorted(measured[i["residue"]], key=lambda m: dist(m, i["phi"], i["psi"], k))[:3]
        w = np.array([1.0 / (1.0 + dist(m, i["phi"], i["psi"], k)) for m in near])
        return float(np.clip(np.dot(w, [m[3] for m in near]) / w.sum(), -150, 100))

    answer = {"predictions": {c["id"]: predict(c) for c in held}}
    for i, x in enumerate("abc"):
        answer[f"channel_{x}"] = components[i]
    for j in range(3):
        answer[f"knob_{j + 1}"] = components[j]
    box.write_notebook("Measured total energy at random angles and random knob settings; neighbour prediction in both.")
    answer["account"] = "Neighbour model over angles and knobs; mapping guessed in list order."
    return answer
