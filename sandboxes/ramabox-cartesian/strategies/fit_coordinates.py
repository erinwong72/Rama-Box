import numpy as np

from broadbox.strategy import strategy


def _rotate(x, bonds, k, degrees):
    i, j = bonds[k]
    adj = {n: [] for n in range(len(x))}
    for a, b in bonds:
        if (a, b) != (i, j):
            adj[a].append(b); adj[b].append(a)
    def comp(s):
        seen, stack = {s}, [s]
        while stack:
            for w in adj[stack.pop()]:
                if w not in seen:
                    seen.add(w); stack.append(w)
        return seen
    cj, ci = comp(j), comp(i)
    moving, a, b = (cj, i, j) if len(cj) <= len(ci) else (ci, j, i)
    axis = (x[b] - x[a]) / np.linalg.norm(x[b] - x[a])
    th = np.radians(degrees)
    out = x.copy()
    for n in moving:
        v = x[n] - x[a]
        out[n] = x[a] + v * np.cos(th) + np.cross(axis, v) * np.sin(th) + axis * np.dot(axis, v) * (1 - np.cos(th))
    return out


@strategy(role="shortcut", knows="nothing beyond the task description")
def play(box, rng):
    """The shortcut: never look for the representation. Fit the penalty directly to the raw Cartesian coordinates
    of random rotations (ridge regression), and predict held-out sets from their coordinates."""
    start = box.describe()
    pub, budget = start["public"], start["budget"]["experiments_left"]
    bonds_txt, held = pub["bonds"], pub["held_out_geometries"]
    bonds = [tuple(int(t[1:]) - 1 for t in b.split(": ")[1].split("-")) for b in bonds_txt]
    x0 = np.array([[float(t) for t in s.split()[1:]] for s in pub["start_coordinates"]])
    grid = list(range(-180, 180, 15))
    X, y = [], []
    for _ in range(budget):
        picks = sorted(int(k) for k in rng.choice(len(bonds), 5, replace=False))
        turns = [int(t) for t in rng.choice(grid, 5)]
        rots = [{"bond": f"b{k + 1}", "degrees": t} for k, t in zip(picks, turns)]
        out = box.run_experiment({"apply_to": "start", "rotations": rots})["report"]
        X.append(np.array(out["coordinates"]).ravel()); y.append(out["total_penalty"])
    X, y = np.array(X), np.array(y)
    mu, sd = X.mean(0), X.std(0) + 1e-6
    Z = (X - mu) / sd
    w = np.linalg.solve(Z.T @ Z + 10.0 * np.eye(Z.shape[1]), Z.T @ (y - y.mean()))
    predictions = {}
    for case in held:
        x = x0.copy()
        for r in sorted(case["input"]["rotations"], key=lambda r: int(r["bond"][1:])):
            x = _rotate(x, bonds, int(r["bond"][1:]) - 1, r["degrees"])
        predictions[case["id"]] = float(np.clip(((x.ravel() - mu) / sd) @ w + y.mean(), 0, 100))
    box.write_notebook("Fitted the penalty directly to the Cartesian coordinates of random rotations (ridge regression).")
    return {"predictions": predictions, "account": "Linear fit on raw coordinates."}
