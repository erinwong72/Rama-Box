"""RamaBox empirical oracle: a map of how often each backbone conformation is seen in high-quality protein structures.

Each residue class has a grid of observed-conformation density (from a published structural database). One
experiment reads the grid at the requested angles and reports a pseudo-energy, -ln(density) scaled, with a
little noise. Nothing is computed from atoms: the map is whatever the structures show.

What differs between worlds (which grid each class name points to, and whether the angle axes are mirrored or
shifted) comes from `context.variant`, whose hidden part is in `private/variants.json`.
"""
import numpy as np

from broadbox import private_file

_GRIDS = np.load(private_file("grids.npz"))
GRIDS = {k: _GRIDS[k] for k in _GRIDS.files}   # each 180 x 180, bins 2 degrees wide, centred on odd degrees


def _lookup(grid, phi, psi):
    """Bilinear reading of a wrapped grid at (phi, psi) degrees."""
    u, w = ((phi + 179) / 2.0) % 180, ((psi + 179) / 2.0) % 180
    i, j = int(np.floor(u)) % 180, int(np.floor(w)) % 180
    fu, fw = u - np.floor(u), w - np.floor(w)
    i2, j2 = (i + 1) % 180, (j + 1) % 180
    return float((1 - fu) * (1 - fw) * grid[i, j] + fu * (1 - fw) * grid[i2, j]
                 + (1 - fu) * fw * grid[i, j2] + fu * fw * grid[i2, j2])


def pseudo_energy(phi, psi, residue_class, v):
    t = v["transform"]
    phi = (-phi if t["mirror_phi"] else phi) + t["shift_phi"]
    psi = psi + t["shift_psi"]
    density = max(_lookup(GRIDS[v["classes"][residue_class]], phi, psi), 1e-6)
    return float(min(100.0, v["scale"] * -np.log(density)))


def oracle(request, hidden, context):
    v = context.variant
    e = pseudo_energy(request["phi"], request["psi"], request["residue_class"], v)
    e += context.rng().normal(0, v["noise"])
    return {"pseudo_energy": round(max(0.0, e), 3)}


def _ranks(x):
    order = np.argsort(np.argsort(x, kind="stable"), kind="stable").astype(float)
    for val in np.unique(x):
        sel = x == val
        if sel.sum() > 1:
            order[sel] = order[sel].mean()
    return order


def _spearman(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if np.ptp(a) == 0 or np.ptp(b) == 0:
        return 0.0
    return float(np.corrcoef(_ranks(a), _ranks(b))[0, 1])


def evaluate(hidden, submission, context):
    cases = hidden["held_out"]["held_out_conformations"]
    truth = np.array([c["truth"] for c in cases])
    stated = np.array([float(submission["predictions"][c["id"]]) for c in cases])
    classes = np.array([c["input"]["residue_class"] for c in cases])
    within = [_spearman(stated[classes == r], truth[classes == r]) for r in sorted(set(classes))
              if (classes == r).sum() >= 3]
    cut = np.quantile(truth, 0.4)
    open_true = truth <= cut
    wins = [1.0 if p < n else 0.5 if p == n else 0.0 for p in stated[open_true] for n in stated[~open_true]]
    return {"within_class_correlation": float(np.mean(within)) if within else 0.0,
            "rank_correlation": _spearman(stated, truth),
            "open_vs_closed": float(np.mean(wins))}
