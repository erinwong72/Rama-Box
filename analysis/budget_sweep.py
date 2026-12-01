"""Budget sweep: how well can scripted explorers reconstruct each oracle's map, and where does it fail?

Three oracles (steric, energetic, empirical; known worlds), three explorers (random, space-filling, uncertainty-seeking),
budgets in points per residue. Truth is the noise-free 24 x 24 grid per residue. Writes budget_sweep.png and
budget_sweep.json. This is a scripted stand-in for an agent, not an agent.
"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/home/user/kev489/broadbox-starter/sandboxes"
ANG = np.arange(-180, 180, 15)
N = len(ANG)

def load_steric():
    sys.path.insert(0, f"{ROOT}/ramabox")
    import importlib; S = importlib.import_module("sandbox")
    v = json.load(open(f"{ROOT}/ramabox/private/variants.json"))["known"]
    return {r: np.array([[S.clash(p, q, r, v)[0] for q in ANG] for p in ANG]) for r in v["roles"]}   # [phi][psi]

def load_energetic():
    g = np.load(f"{ROOT}/ramabox-energetic/local/energy_grids.npz")
    v = json.load(open(f"{ROOT}/ramabox-energetic/private/variants.json"))["known"]
    out = {}
    for name, key in v["residues"].items():
        grid = g[f"{key}|1"].T                                    # file is [psi][phi]
        out[name] = np.clip(grid - v["offsets"][name], 0, 100)
    return out

def load_empirical():
    import broadbox
    broadbox.private_file = lambda n: f"{ROOT}/ramabox-empirical/private/{n}"
    sys.path.insert(0, f"{ROOT}/ramabox-empirical")
    sys.modules.pop("sandbox", None)
    import importlib; S = importlib.import_module("sandbox")
    v = json.load(open(f"{ROOT}/ramabox-empirical/private/variants.json"))["known"]
    return {r: np.array([[S.pseudo_energy(p, q, r, v) for q in ANG] for p in ANG]) for r in v["classes"]}

def circ(a, b):
    d = np.abs(a - b) % 360
    return np.minimum(d, 360 - d)

def predict(pts, vals, rng=None, k=4):
    """Inverse-distance interpolation of the whole grid from measured (phi_idx, psi_idx) points on the torus."""
    gi, gj = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    pi, pj = np.array(pts).T
    di = np.minimum(np.abs(gi[..., None] - pi), N - np.abs(gi[..., None] - pi))
    dj = np.minimum(np.abs(gj[..., None] - pj), N - np.abs(gj[..., None] - pj))
    d = np.sqrt(di ** 2 + dj ** 2)
    idx = np.argsort(d, axis=-1)[..., :k]
    dd = np.take_along_axis(d, idx, -1)
    w = 1.0 / (dd + 0.5) ** 2
    v = np.array(vals)[idx]
    return (w * v).sum(-1) / w.sum(-1), v.std(-1)

def explore(grid, budget, strategy, rng):
    pts = []
    first = rng.integers(0, N, 2)
    pts.append(tuple(first))
    allp = [(i, j) for i in range(N) for j in range(N)]
    while len(pts) < budget:
        if strategy == "random":
            c = allp[rng.integers(len(allp))]
        else:
            vals = [grid[p] for p in pts]
            if strategy == "space-filling":
                _, _ = None, None
                pi, pj = np.array(pts).T
                best, c = -1, None
                for p in allp:
                    di = np.minimum(abs(p[0] - pi), N - abs(p[0] - pi)); dj = np.minimum(abs(p[1] - pj), N - abs(p[1] - pj))
                    m = np.sqrt(di ** 2 + dj ** 2).min()
                    if m > best: best, c = m, p
            else:   # uncertainty: where the nearest measured values disagree most, among far-enough points
                if len(pts) < 4:
                    c = allp[rng.integers(len(allp))]
                else:
                    _, spread = predict(pts, vals)
                    spread = spread + 1e-9 * rng.random(spread.shape)
                    for p in pts: spread[p] = -1
                    c = np.unravel_index(np.argmax(spread), spread.shape)
        if tuple(c) not in pts:
            pts.append(tuple(c))
    return pts

def spearman(a, b):
    ra, rb = np.argsort(np.argsort(a.ravel())), np.argsort(np.argsort(b.ravel()))
    return float(np.corrcoef(ra, rb)[0, 1])

def regions():
    P, Q = np.meshgrid(ANG, ANG, indexing="ij")
    return {"beta (phi<-45, psi>90 or <-165)": (P < -45) & ((Q > 90) | (Q < -165)),
            "alpha-R (phi -160..-20, psi -80..20)": (P >= -160) & (P <= -20) & (Q >= -80) & (Q <= 20),
            "alpha-L (phi 30..90, psi 0..90)": (P >= 30) & (P <= 90) & (Q >= 0) & (Q <= 90),
            "positive phi, elsewhere": (P > 0) & ~((P >= 30) & (P <= 90) & (Q >= 0) & (Q <= 90)),
            "bridge / left (phi<-45, psi -165..90, not alpha-R)": (P < -45) & (Q >= -165) & (Q <= 90) & ~((P >= -160) & (P <= -20) & (Q >= -80) & (Q <= 20))}

if __name__ == "__main__":
    oracles = {"steric": load_steric(), "energetic": load_energetic(), "empirical": load_empirical()}
    budgets = [5, 10, 20, 40, 80]
    strategies = ["random", "space-filling", "uncertainty"]
    reps = 12
    res = {o: {s: {b: [] for b in budgets} for s in strategies} for o in oracles}
    errmaps = {o: {b: np.zeros((N, N)) for b in budgets} for o in oracles}
    count = {o: 0 for o in oracles}
    for o, grids in oracles.items():
        for rname, grid in grids.items():
            std = grid.std()
            for s in strategies:
                for b in budgets:
                    for r in range(reps if s != "space-filling" else 3):
                        rng = np.random.default_rng(1000 * b + r)
                        pts = explore(grid, b, s, rng)
                        pred, _ = predict(pts, [grid[p] for p in pts])
                        res[o][s][b].append(spearman(pred, grid))
                        if s == "uncertainty":
                            errmaps[o][b] += np.abs(pred - grid) / std
            count[o] += 1
            print(o, rname, flush=True)
    summary = {o: {s: {str(b): float(np.mean(v)) for b, v in d.items()} for s, d in ss.items()} for o, ss in res.items()}
    reg = regions()
    regsum = {o: {str(b): {name: float((errmaps[o][b] / (count[o])*1.0)[m].mean() / (len(strategies) and 1) / reps) for name, m in reg.items()} for b in (10, 40)} for o in oracles}
    json.dump({"rank_correlation_by_budget": summary, "normalised_error_by_region": regsum, "points_per_residue": budgets}, open("budget_sweep.json", "w"), indent=1)
    fig, ax = plt.subplots(1, 4, figsize=(18, 4.2))
    for k, o in enumerate(oracles):
        for s in strategies:
            ax[k].plot(budgets, [np.mean(res[o][s][b]) for b in budgets], marker="o", label=s)
        ax[k].set_title(f"{o}: whole-map rank correlation"); ax[k].set_xlabel("experiments per residue"); ax[k].set_ylim(0, 1); ax[k].set_xscale("log")
        ax[k].grid(alpha=.3)
    ax[0].legend()
    for o in oracles:
        e = errmaps[o][20 if 20 in budgets else 10] / (count[o] * reps)
        ax[3].plot([np.mean(e[m]) for m in reg.values()], marker="s", label=o)
    ax[3].set_xticks(range(len(reg))); ax[3].set_xticklabels([n.split(" (")[0] for n in reg], rotation=30, ha="right", fontsize=8)
    ax[3].set_title("normalised error by region (uncertainty explorer, 20/residue)"); ax[3].legend(); ax[3].grid(alpha=.3)
    fig.tight_layout(); fig.savefig("budget_sweep.png", dpi=130)
    # error heatmaps at 20 per residue, averaged over residues
    fig2, ax2 = plt.subplots(1, 3, figsize=(13, 4.2))
    for k, o in enumerate(oracles):
        e = errmaps[o][20] / (count[o] * reps)
        im = ax2[k].imshow(e.T, origin="lower", extent=[-187.5, 172.5, -187.5, 172.5], cmap="magma_r")
        ax2[k].set_title(f"{o}: where it is hardest to explain"); ax2[k].set_xlabel("phi"); ax2[k].set_ylabel("psi")
        fig2.colorbar(im, ax=ax2[k], shrink=0.8, label="error / std (20 per residue)")
    fig2.tight_layout(); fig2.savefig("error_maps.png", dpi=130)
    print(json.dumps(summary, indent=1)); print(json.dumps(regsum, indent=1))
