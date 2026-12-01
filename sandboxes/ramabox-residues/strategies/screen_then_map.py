import numpy as np

from broadbox.strategy import strategy


def _circ(a, b):
    d = abs(a - b) % 360
    return min(d, 360 - d)


@strategy(role="reference", knows="nothing beyond the task description")
def play(box, rng):
    """Rotate every bond once to see which ones move the molecule, which strain it and which change how atoms
    crowd; then map the two bonds that matter most and add a strain term for the stiff ones."""
    start = box.describe()
    pub, left = start["public"], start["budget"]["experiments_left"]
    bonds, held = pub["bond_ids"], pub["held_out_geometries"]
    x0 = np.array([[float(t) for t in s.split()[1:]] for s in pub["start_coordinates"]])
    log = []

    def run(rots):
        out = box.run_experiment({"apply_to": "start", "rotations": [{"bond": b, "degrees": int(d)} for b, d in sorted(rots, key=lambda r: int(r[0][1:]))]})["report"]
        log.append((dict(rots), out))
        return out

    info = {}
    for b in bonds:                                              # 1. screen: each bond turned by 90 degrees
        out = run([(b, 90)])
        info[b] = {"moved": float(np.abs(np.array(out["coordinates"]) - x0).max()), "strain90": out["strain"]}
    active = [b for b in bonds if info[b]["moved"] > 0.05]
    stiff = [b for b in active if info[b]["strain90"] > 5]
    soft = [b for b in active if b not in stiff]
    effect = {}
    for b in soft:                                               # 2. which free bonds change the crowding
        effect[b] = max(run([(b, d)])["clash_penalty"] for d in (-120, -60, 60, 120, -180))
    ranked = sorted(soft, key=lambda b: -effect[b])
    top = [b for b in ranked[:3] if effect[b] > 0.5] or ranked[:2]
    top = sorted(top, key=lambda b: int(b[1:]))
    pts = [(tuple(dict(r).get(b, 0) for b in top), o["clash_penalty"]) for r, o in log
           if set(r) <= set(top) and len(r) > 0]
    pts.append(((0,) * len(top), 0.0))
    grid = list(range(-180, 180, 15))
    while len(log) < left:                                       # 3. map those bonds with what is left
        a = tuple(int(rng.choice(grid)) for _ in top)
        out = run(list(zip(top, a)))
        pts.append((a, out["clash_penalty"]))
    predictions = {}
    for case in held:
        rot = {r["bond"]: r["degrees"] for r in case["input"]["rotations"]}
        x = tuple(rot.get(b, 0) for b in top)
        dist = lambda p: sum(_circ(u, w) ** 2 for u, w in zip(p[0], x))
        near = sorted(pts, key=dist)[:3]
        w = np.array([1.0 / (1.0 + dist(p)) for p in near])
        clash = float(np.dot(w, [p[1] for p in near]) / w.sum())
        strain = sum(info[b]["strain90"] * (1 - np.cos(np.radians(rot.get(b, 0)))) for b in stiff)
        predictions[case["id"]] = float(np.clip(clash + strain, 0, 100))
    box.write_notebook(f"Rotated every bond once: {len(active)} moved the molecule, {len(stiff)} strained it. "
                       f"Mapped the free bonds (up to three) that changed the crowding most ({top}) and added a strain term.")
    return {"predictions": predictions, "account": f"Two free rotations ({top}) set the crowding; {stiff} are stiff."}
