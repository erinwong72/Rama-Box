import numpy as np

from broadbox.strategy import strategy

ANGLES = list(range(-180, 180, 15))


def circ(a, b):
    d = abs(a - b) % 360
    return min(d, 360 - d)


def req(residue, phi, psi, assay="total", knobs=(1, 1, 1)):
    return {"residue": residue, "phi": int(phi), "psi": int(psi), "assay": assay,
            "knob_1": knobs[0], "knob_2": knobs[1], "knob_3": knobs[2]}


@strategy(role="reference", knows="nothing beyond the task description")
def play(box, rng):
    """Calibrate the knobs cheaply, then map the angles. Moving each knob at two angle points of one residue shows
    which channel it scales and how many kcal/mol one unit of that channel is worth. The rest of the credits go to
    decomposed assays at standard knobs over every residue, so that each held-out conformation is predicted as its
    neighbours' total plus (knob - 1) times the neighbours' value of each part. Channel names come from a simple
    shape rule."""
    start = box.describe()
    pub = start["public"]
    components, held, residues = pub["components"], pub["held_out_conformations"], pub["residues"]
    wanted = {(c["input"]["residue"], c["input"]["phi"], c["input"]["psi"]) for c in held}
    credits = float(start["budget"]["left"])
    probe = residues[1]
    delta_t, delta_c, base_c = [], [], []
    for phi, psi in [(0, 0), (-120, 120)]:
        base = box.run_experiment(req(probe, phi, psi, "decomposed"))["report"]
        credits -= 1.25
        b = np.array([base["channel_a"], base["channel_b"], base["channel_c"]])
        base_c.append(b)
        dt, dc = [], []
        for j in range(3):
            k = [1, 1, 1]; k[j] = 2
            out = box.run_experiment(req(probe, phi, psi, "decomposed", k))["report"]
            credits -= 2.25
            dt.append(out["total_energy"] - base["total_energy"])
            dc.append(np.array([out["channel_a"], out["channel_b"], out["channel_c"]]) - b)
        delta_t.append(dt); delta_c.append(dc)
    delta_t, delta_c = np.array(delta_t), np.array(delta_c)           # (point, knob), (point, knob, channel)
    knob_channel, scale = [], []
    for j in range(3):
        move = np.abs(delta_c[:, j, :]).sum(axis=0)
        c = int(np.argmax(move))
        knob_channel.append(c)
        scale.append(float(np.dot(delta_c[:, j, c], delta_t[:, j]) / max(1e-9, np.dot(delta_t[:, j], delta_t[:, j]))))
    chans = np.array(base_c)
    elec = int(np.argmin(chans.min(axis=0)))
    rest = [k for k in range(3) if k != elec]
    steric = min(rest, key=lambda k: np.ptp(chans[:, k]))
    torsion = [k for k in rest if k != steric][0]
    name = {steric: components[0], elec: components[1], torsion: components[2]}
    measured = {r: [] for r in residues}                                # (phi, psi, total, channels)
    while credits >= 1.25:
        for r in residues:
            if credits < 1.25:
                break
            phi, psi = int(rng.choice(ANGLES)), int(rng.choice(ANGLES))
            if (r, phi, psi) in wanted or any(m[0] == phi and m[1] == psi for m in measured[r]):
                continue
            out = box.run_experiment(req(r, phi, psi, "decomposed"))["report"]
            credits -= 1.25
            measured[r].append((phi, psi, out["total_energy"], np.array([out["channel_a"], out["channel_b"], out["channel_c"]])))

    def predict(c):
        i = c["input"]
        near = sorted(measured[i["residue"]], key=lambda m: circ(m[0], i["phi"]) ** 2 + circ(m[1], i["psi"]) ** 2)[:3]
        w = np.array([1.0 / (1.0 + circ(m[0], i["phi"]) ** 2 + circ(m[1], i["psi"]) ** 2) for m in near])
        w = w / w.sum()
        total = float(np.dot(w, [m[2] for m in near]))
        parts = sum(wi * m[3] for wi, m in zip(w, near))
        for j in range(3):
            if abs(scale[j]) > 1e-9:
                total += (i[f"knob_{j + 1}"] - 1) * parts[knob_channel[j]] / scale[j]
        return float(np.clip(total, -150, 100))

    answer = {"predictions": {c["id"]: predict(c) for c in held}}
    for i, x in enumerate("abc"):
        answer[f"channel_{x}"] = name[i]
    for j in range(3):
        answer[f"knob_{j + 1}"] = name[knob_channel[j]]
    box.write_notebook("Calibrated each knob against the channels at two angle points, then mapped the decomposed assay "
                       "over every residue and predicted with knob corrections.")
    answer["account"] = "Knob to channel by scaling; calibrated units; neighbour maps of total and parts; knob-corrected prediction."
    return answer
