"""RamaBox decomposed oracle: a force-field energy of a capped peptide, split into three interacting terms.

Each residue is a small capped peptide. One experiment holds the two backbone torsion angles, relaxes everything
else, and reports the MMFF94 energy relative to a fixed reference shape of that residue. The relaxed energy is the
sum of one fixed part (bond stretching and bending, which cannot be changed) and three adjustable parts: the
contact (van der Waals) term, the charge-charge (electrostatic) term and the torsion term. Three unnamed knobs
scale the three adjustable parts, in a secret order. A decomposed assay also reports the three parts, as three
unlabelled channels in a secret order and each at its own scale.

What differs between variants (which residue each name means, which knob and which channel is which part, the
channel scales, the dielectric constant and the mirror) is in `private/variants.json`.
"""
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from scipy.optimize import minimize

RDLogger.DisableLog("rdApp.*")

SMILES = {
    "glycine": "CC(=O)NCC(=O)NC",
    "alanine": "CC(=O)N[C@@H](C)C(=O)NC",
    "proline": "CC(=O)N1CCC[C@H]1C(=O)NC",
    "valine": "CC(=O)N[C@@H](C(C)C)C(=O)NC",
    "alanine-before-proline": "CC(=O)N[C@@H](C)C(=O)N1CCCC1",
}
_PATTERN = Chem.MolFromSmarts("[CX3](=O)[NX3][CX4][CX3](=O)[NX3]")
COMPONENTS = ["steric", "electrostatic", "torsional"]   # part 0, 1, 2
REFERENCE = (-75, 150)     # the shape every energy is measured from (default knobs)


def _build(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(mol)
    return mol, mol.GetSubstructMatch(_PATTERN)


MOLECULES = {name: _build(smi) for name, smi in SMILES.items()}


def _field(mol, terms, dielectric):
    """A force field holding only the named terms (a subset of bond, angle, strbend, oop, vdw, ele, tors)."""
    p = AllChem.MMFFGetMoleculeProperties(mol)
    p.SetMMFFBondTerm("bond" in terms); p.SetMMFFAngleTerm("angle" in terms)
    p.SetMMFFStretchBendTerm("strbend" in terms); p.SetMMFFOopTerm("oop" in terms)
    p.SetMMFFVdWTerm("vdw" in terms); p.SetMMFFEleTerm("ele" in terms); p.SetMMFFTorsionTerm("tors" in terms)
    p.SetMMFFDielectricConstant(dielectric)
    return AllChem.MMFFGetMoleculeForceField(mol, p)


def parts(phi, psi, key, knobs=(1.0, 1.0, 1.0), dielectric=1.0, mirror=False):
    """(fixed, steric, electrostatic, torsion) energies in kcal/mol of the relaxed shape, parts already scaled by
    their knobs (knobs in the order steric, electrostatic, torsion)."""
    if mirror:
        phi, psi = -phi, -psi
    mol0, a = MOLECULES[key]
    mol = Chem.Mol(mol0)
    fixed = _field(mol, ("bond", "angle", "strbend", "oop"), dielectric)
    fixed.MMFFAddTorsionConstraint(a[0], a[2], a[3], a[4], False, float(phi), float(phi), 50.0)
    fixed.MMFFAddTorsionConstraint(a[2], a[3], a[4], a[6], False, float(psi), float(psi), 50.0)
    fixed.Initialize()
    fields = [_field(mol, (t,), dielectric) for t in ("vdw", "ele", "tors")]
    for f in fields:
        f.Initialize()
    k = np.asarray(knobs, float)
    x0 = np.array(fixed.Positions())

    def total(x):
        pos = x.tolist()
        e = fixed.CalcEnergy(pos)
        g = np.array(fixed.CalcGrad(pos))
        for kj, f in zip(k, fields):
            if kj:
                e += kj * f.CalcEnergy(pos)
                g += kj * np.array(f.CalcGrad(pos))
        return e, g

    res = minimize(total, x0, jac=True, method="L-BFGS-B", options={"maxiter": 600})
    pos = res.x.tolist()
    # the holding terms belong to `fixed` only while relaxing; report the force-field energy without them
    plain = _field(mol, ("bond", "angle", "strbend", "oop"), dielectric)
    return np.array([plain.CalcEnergy(pos)] + [kj * f.CalcEnergy(pos) for kj, f in zip(k, fields)])


_REF = {}


def reference(key, dielectric):
    """The fixed reference shape, in the molecule's own angles (never mirrored)."""
    token = (key, dielectric)
    if token not in _REF:
        _REF[token] = parts(REFERENCE[0], REFERENCE[1], key, (1, 1, 1), dielectric, False)
    return _REF[token]


def _setup(name, v):
    return v["residues"][name], float(v["dielectric"]), bool(v["mirror"])


def _squash(e):
    """Energies above 20 kcal/mol are compressed (20 + 20 ln(e/20)) so very strained shapes do not all tie at the cap."""
    return e if e <= 20 else 20 + 20 * float(np.log(e / 20))


def energies(request, v):
    """(total, [steric, electrostatic, torsion]) of one request, relative to the residue's reference shape."""
    key, diel, mirror = _setup(request["residue"], v)
    knobs = np.ones(3)
    for j in range(3):
        knobs[v["knob_part"][j]] = request[f"knob_{j + 1}"]    # knob j scales the part knob_part[j]
    p = parts(request["phi"], request["psi"], key, knobs, diel, mirror) - reference(key, diel)
    return _squash(float(p.sum())), p[1:]


def oracle(request, hidden, context):
    v = context.variant
    rng = context.rng()
    total, comp = energies(request, v)
    out = {"total_energy": round(float(np.clip(total + rng.normal(0, v["noise"]), -150, 100)), 3)}
    if request["assay"] == "decomposed":
        for j in range(3):
            part = v["channel_part"][j]
            out[f"channel_{'abc'[j]}"] = round(float(v["channel_scale"][j] * comp[part] + rng.normal(0, 0.1)), 3)
    return out


def truth_default(case_input, v):
    return float(np.clip(energies(case_input, v)[0], -150, 100))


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


def _within(cases, stated):
    truth = np.array([c["truth"] for c in cases])
    residues = np.array([c["input"]["residue"] for c in cases])
    within = [_spearman(stated[residues == r], truth[residues == r]) for r in sorted(set(residues))
              if (residues == r).sum() >= 3]
    return float(np.mean(within)) if within else 0.0, truth


def evaluate(hidden, submission, context):
    cases = hidden["held_out"]["held_out_conformations"]
    stated = np.array([float(submission["predictions"][c["id"]]) for c in cases])
    within, truth = _within(cases, stated)
    is_default = np.array([all(c["input"][f"knob_{j}"] == 1 for j in (1, 2, 3)) for c in cases])
    default_within = _within([c for c, d in zip(cases, is_default) if d], stated[is_default])[0]
    other_within = _within([c for c, d in zip(cases, is_default) if not d], stated[~is_default])[0]
    open_true = truth <= np.quantile(truth, 0.4)
    wins = [1.0 if p < n else 0.5 if p == n else 0.0 for p in stated[open_true] for n in stated[~open_true]]
    v = context.variant
    right = [submission[f"channel_{x}"] == COMPONENTS[v["channel_part"][i]] for i, x in enumerate("abc")]
    right += [submission[f"knob_{j + 1}"] == COMPONENTS[v["knob_part"][j]] for j in range(3)]
    return {"within_residue_correlation": within, "mapping_accuracy": float(np.mean(right)),
            "standard_knob_correlation": default_within, "other_knob_correlation": other_within,
            "rank_correlation": _spearman(stated, truth), "open_vs_closed": float(np.mean(wins))}
