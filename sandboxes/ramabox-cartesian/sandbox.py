"""RamaBox Hard oracle: a capped peptide handed over as atoms, bonds and Cartesian coordinates.

The agent chooses bonds and rotates part of the molecule about each one. The oracle applies the rotations to
the starting coordinates and reports the new coordinates, a steric clash penalty between atoms that are not
bonded to each other, and a strain penalty for twisting the stiff amide bonds. Nothing in the files names
which bonds matter: rotating a bond that holds a terminal atom changes nothing, rotating an amide bond
strains the molecule, and only a few rotations change how atoms crowd.

What differs between worlds (the starting geometry, atom sizes, contact scales, strain stiffness and handedness)
comes from `context.variant`, whose hidden part is in `private/variants.json`.
"""
import numpy as np

RADIUS = {"C": 1.70, "N": 1.55, "O": 1.52, "H": 1.10}


def _unit(v):
    return v / np.linalg.norm(v)


def _place(a, b, c, length, angle, dihedral):
    angle, dihedral = np.radians(angle), np.radians(dihedral)
    bc = _unit(c - b)
    n = _unit(np.cross(b - a, bc))
    m = np.cross(n, bc)
    d = np.array([-np.cos(angle), np.sin(angle) * np.cos(dihedral), np.sin(angle) * np.sin(dihedral)])
    return c + length * (d[0] * bc + d[1] * m + d[2] * n)


def build_reference(phi, psi, tau, mirror):
    """Atoms of Ac-Ala-NMe with every hydrogen: (names, elements, xyz array, bonds as index pairs)."""
    atoms, bonds = {}, []

    def add(name, el, xyz, parent=None):
        atoms[name] = (el, xyz)
        if parent:
            bonds.append((parent, name))

    N = np.zeros(3)
    CA = np.array([1.458, 0.0, 0.0])
    t = np.radians(180 - tau)
    C = CA + 1.525 * np.array([np.cos(t), np.sin(t), 0.0])
    add("N", "N", N); add("CA", "C", CA, "N"); add("C", "C", C, "CA")
    C0 = _place(C, CA, N, 1.329, 121.7, phi); add("C0", "C", C0, "N")
    add("O0", "O", _place(CA, N, C0, 1.231, 122.0, 0.0), "C0")
    CAC = _place(CA, N, C0, 1.52, 116.0, 180.0); add("CAC", "C", CAC, "C0")
    N2 = _place(N, CA, C, 1.329, 116.2, psi); add("N2", "N", N2, "C")
    add("O1", "O", _place(N, CA, C, 1.231, 120.8, psi + 180.0), "C")
    CM = _place(CA, C, N2, 1.458, 121.7, 180.0); add("CM", "C", CM, "N2")
    add("H2", "H", _place(CA, C, N2, 1.0, 119.0, 0.0), "N2")
    add("H", "H", _place(C, CA, N, 1.0, 119.0, phi + 180.0), "N")
    add("HA", "H", _place(C, N, CA, 1.09, 109.5, 122.6), "CA")
    CB = _place(C, N, CA, 1.53, 110.5, -122.6); add("CB", "C", CB, "CA")
    for tag, (a, b, c, parent) in {"AC": ("N", "C0", "CAC", None), "M": ("C", "N2", "CM", None), "B": ("N", "CA", "CB", None)}.items():
        ca, cb, cc = atoms[a][1], atoms[b][1], atoms[c][1]
        for k, ang in enumerate((60.0, 180.0, -60.0)):
            add(f"H{tag}{k + 1}", "H", _place(ca, cb, cc, 1.09, 109.5, ang), c)
    names = list(atoms)
    xyz = np.array([atoms[n][1] for n in names])
    if mirror:
        xyz = xyz * np.array([1.0, -1.0, 1.0])
    idx = {n: i for i, n in enumerate(names)}
    return names, [atoms[n][0] for n in names], xyz, [(idx[a], idx[b]) for a, b in bonds]


def _side(bonds, n, i, j):
    """Atoms on j's side of bond (i, j), and the other side; rotation moves the smaller (ties: j's) side."""
    adj = {k: [] for k in range(n)}
    for a, b in bonds:
        if (a, b) in ((i, j), (j, i)):
            continue
        adj[a].append(b); adj[b].append(a)
    def comp(s):
        seen, stack = {s}, [s]
        while stack:
            for w in adj[stack.pop()]:
                if w not in seen:
                    seen.add(w); stack.append(w)
        return seen
    cj, ci = comp(j), comp(i)
    return (cj, i, j) if len(cj) <= len(ci) else (ci, j, i)


def rotate(xyz, bonds, bond_index, degrees):
    """Rotate the smaller side of one bond about the bond axis by `degrees` (right-handed)."""
    i, j = bonds[bond_index]
    moving, a, b = _side(bonds, len(xyz), i, j)
    axis = _unit(xyz[b] - xyz[a])
    th = np.radians(degrees)
    out = xyz.copy()
    for k in moving:
        v = xyz[k] - xyz[a]
        out[k] = xyz[a] + v * np.cos(th) + np.cross(axis, v) * np.sin(th) + axis * np.dot(axis, v) * (1 - np.cos(th))
    return out


def apply_rotations(xyz, bonds, rotations):
    for r in sorted(rotations, key=lambda r: int(r["bond"][1:])):
        xyz = rotate(xyz, bonds, int(r["bond"][1:]) - 1, r["degrees"])
    return xyz


def _dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - np.dot(b0, b1) * b1, b2 - np.dot(b2, b1) * b1
    return np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w)))


def penalties(xyz, elements, bonds, v, amides):
    n = len(xyz)
    sep = np.full((n, n), 99)
    for i in range(n):
        sep[i, i] = 0
    for a, b in bonds:
        sep[a, b] = sep[b, a] = 1
    for k in range(n):
        sep = np.minimum(sep, sep[:, [k]] + sep[[k], :])
    rad = np.array([RADIUS[e] for e in elements]) * v["radius_scale"]
    dist = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
    limit = np.where(sep >= 4, v["scale_far"], v["scale_near"]) * (rad[:, None] + rad[None, :])
    mask = np.triu(sep >= 3, k=1)
    clash = float(np.sum(np.clip(limit - dist, 0, None)[mask] ** 2) * v["weight"])
    strain = 0.0
    for quad in amides:
        omega = _dihedral(*[xyz[q] for q in quad])
        strain += v["strain"] * (1.0 + np.cos(np.radians(omega)))
    return min(clash, 100.0), min(strain, 100.0)


def _world(v):
    names, elements, xyz, bonds = build_reference(v["phi0"], v["psi0"], v["tau"], v["mirror"])
    idx = {n: i for i, n in enumerate(names)}
    amides = [[idx["CA"], idx["N"], idx["C0"], idx["CAC"]], [idx["CA"], idx["C"], idx["N2"], idx["CM"]]]
    return names, elements, xyz, bonds, amides


def oracle(request, hidden, context):
    v = context.variant
    names, elements, xyz0, bonds, amides = _world(v)
    xyz = apply_rotations(xyz0, bonds, request["rotations"])
    clash, strain = penalties(xyz, elements, bonds, v, amides)
    noise = context.rng().normal(0, v["noise"], 2)
    clash, strain = max(0.0, clash + noise[0]), max(0.0, strain + noise[1])
    return {"clash_penalty": round(float(clash), 3), "strain": round(float(strain), 3),
            "total_penalty": round(float(min(100.0, clash + strain)), 3),
            "coordinates": [[round(float(x), 3) for x in row] for row in xyz]}


def true_total(rotations, v):
    names, elements, xyz0, bonds, amides = _world(v)
    clash, strain = penalties(apply_rotations(xyz0, bonds, rotations), elements, bonds, v, amides)
    return min(100.0, clash + strain)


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
    cases = hidden["held_out"]["held_out_geometries"]
    truth = np.array([c["truth"] for c in cases])
    stated = np.array([float(submission["predictions"][c["id"]]) for c in cases])
    cut = np.quantile(truth, 0.4)
    open_true = truth <= cut
    wins = [1.0 if p < n else 0.5 if p == n else 0.0 for p in stated[open_true] for n in stated[~open_true]]
    return {"rank_correlation": _spearman(stated, truth), "open_vs_closed": float(np.mean(wins))}
