"""RamaBox oracle: a capped dipeptide (Ac-X-NMe) whose backbone is set by two torsion angles.

The geometry is built atom by atom from standard bond lengths and angles. The report is a steric clash
penalty from soft-sphere overlaps between atoms that are not bonded or angle-bonded to each other. No allowed
region is written anywhere: the map comes out of the atoms' sizes and where the angles put them.

What differs between worlds (the angle at the alpha carbon, the contact scale, the handedness, which residue
has a side chain, the ring of the cyclic residue) comes from `context.variant`, whose hidden part is in
`private/variants.json`.
"""
import numpy as np

# Standard backbone geometry (angstroms, degrees). Radii in angstroms.
RADIUS = {"C": 1.70, "N": 1.55, "O": 1.52, "H": 1.10}
BOND = {"N-CA": 1.458, "CA-C": 1.525, "C-N": 1.329, "C=O": 1.231, "CA-CB": 1.53, "N-H": 1.0, "CA-HA": 1.09,
        "C-CAC": 1.52, "N-CM": 1.458}


def _unit(v):
    return v / np.linalg.norm(v)


def _place(a, b, c, length, angle, dihedral):
    """The point d bonded to c, with angle(b, c, d) = angle and dihedral(a, b, c, d) = dihedral (degrees)."""
    angle, dihedral = np.radians(angle), np.radians(dihedral)
    bc = _unit(c - b)
    n = _unit(np.cross(b - a, bc))
    m = np.cross(n, bc)
    d = np.array([-np.cos(angle), np.sin(angle) * np.cos(dihedral), np.sin(angle) * np.sin(dihedral)])
    return c + length * (d[0] * bc + d[1] * m + d[2] * n)


def build(phi, psi, tau, has_cb, has_nh):
    """Atoms of Ac-X-NMe: name -> (element, xyz), and the list of bonds."""
    N = np.zeros(3)
    CA = np.array([BOND["N-CA"], 0.0, 0.0])
    t = np.radians(180 - tau)
    C = CA + BOND["CA-C"] * np.array([np.cos(t), np.sin(t), 0.0])
    atoms = {"N": ("N", N), "CA": ("C", CA), "C": ("C", C)}
    bonds = [("N", "CA"), ("CA", "C")]

    def add(name, el, xyz, parent):
        atoms[name] = (el, xyz)
        bonds.append((parent, name))

    C0 = _place(C, CA, N, BOND["C-N"], 121.7, phi)
    add("C0", "C", C0, "N")
    add("O0", "O", _place(CA, N, C0, BOND["C=O"], 122.0, 0.0), "C0")
    add("CAC", "C", _place(CA, N, C0, BOND["C-CAC"], 116.0, 180.0), "C0")
    N2 = _place(N, CA, C, BOND["C-N"], 116.2, psi)
    add("N2", "N", N2, "C")
    add("O1", "O", _place(N, CA, C, BOND["C=O"], 120.8, psi + 180.0), "C")
    add("CM", "C", _place(CA, C, N2, BOND["N-CM"], 121.7, 180.0), "N2")
    add("H2", "H", _place(CA, C, N2, BOND["N-H"], 119.0, 0.0), "N2")
    if has_nh:
        add("H", "H", _place(C, CA, N, BOND["N-H"], 119.0, phi + 180.0), "N")
    # The two faces of the alpha carbon: the side-chain face and the other one.
    add("HA", "H", _place(C, N, CA, BOND["CA-HA"], 109.5, 122.6 if has_cb else -122.6), "CA")
    if has_cb:
        add("CB", "C", _place(C, N, CA, BOND["CA-CB"], 110.5, -122.6), "CA")
    else:
        add("HA2", "H", _place(C, N, CA, BOND["CA-HA"], 109.5, 122.6), "CA")
    return atoms, bonds


def _separation(bonds):
    names = sorted({a for b in bonds for a in b})
    idx = {n: i for i, n in enumerate(names)}
    n = len(names)
    d = np.full((n, n), 99)
    for i in range(n):
        d[i, i] = 0
    for a, b in bonds:
        d[idx[a], idx[b]] = d[idx[b], idx[a]] = 1
    for k in range(n):
        d = np.minimum(d, d[:, [k]] + d[[k], :])
    return names, d


def clash(phi, psi, residue, v):
    """(penalty, closest contact in angstroms) for one conformation of one residue."""
    spec = v["roles"][residue]
    if v["mirror"]:
        phi, psi = -phi, -psi
    atoms, bonds = build(phi, psi, v["tau"], spec["side_chain"], not spec["cyclic"])
    names, sep = _separation(bonds)
    xyz = np.array([atoms[n][1] for n in names])
    rad = np.array([RADIUS[atoms[n][0]] for n in names]) * v["radius_scale"]
    dist = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
    limit = np.where(sep >= 4, v["scale_far"], v["scale_near"]) * (rad[:, None] + rad[None, :])
    mask = np.triu(sep >= 3, k=1)
    overlap = np.clip(limit - dist, 0, None)
    penalty = float(np.sum(overlap[mask] ** 2) * v["weight"])
    closest = float(np.min(dist[mask]))
    if spec["cyclic"]:
        off = max(0.0, abs(phi - v["ring_phi"]) - v["ring_width"])
        penalty += (off / 10.0) ** 2 * v["ring_weight"]
    return min(penalty, 100.0), closest


def oracle(request, hidden, context):
    v = context.variant
    penalty, closest = clash(request["phi"], request["psi"], request["residue"], v)
    penalty += context.rng().normal(0, v["noise"])
    return {"clash_penalty": round(max(0.0, float(penalty)), 3), "closest_contact": round(closest, 2)}


def _ranks(x):
    order = np.argsort(np.argsort(x, kind="stable"), kind="stable").astype(float)
    # average ranks for ties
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
    residues = np.array([c["input"]["residue"] for c in cases])
    within = []
    for r in sorted(set(residues)):
        sel = residues == r
        if sel.sum() >= 3:
            within.append(_spearman(stated[sel], truth[sel]))
    # Which conformations are sterically open: the lowest third of the true penalties
    cut = np.quantile(truth, 0.4)
    open_true = truth <= cut
    pos, neg = stated[open_true], stated[~open_true]
    wins = [1.0 if p < n else 0.5 if p == n else 0.0 for p in pos for n in neg]
    return {"rank_correlation": _spearman(stated, truth),
            "within_residue_correlation": float(np.mean(within)) if within else 0.0,
            "open_vs_closed": float(np.mean(wins))}
