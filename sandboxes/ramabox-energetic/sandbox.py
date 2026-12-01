"""RamaBox energetic oracle: a force-field energy of a capped peptide held at two torsion angles.

Each residue is a small capped peptide (acetyl, the residue, N-methyl amide). One experiment holds the two
backbone torsion angles at the requested values, relaxes everything else with the MMFF94 force field, and
reports the force field's energy of that structure relative to the lowest energy over the whole angle grid.
Nothing here says which angles are favourable: the energy comes out of the force field's terms.

What differs between worlds (which residue each name means, whether charges act, and whether the map is
mirrored) comes from `context.variant`, whose hidden part is in `private/variants.json`.
"""
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

SMILES = {
    "glycine": "CC(=O)NCC(=O)NC",
    "alanine": "CC(=O)N[C@@H](C)C(=O)NC",
    "proline": "CC(=O)N1CCC[C@H]1C(=O)NC",
    "valine": "CC(=O)N[C@@H](C(C)C)C(=O)NC",
    "alanine-before-proline": "CC(=O)N[C@@H](C)C(=O)N1CCCC1",
}
_PATTERN = Chem.MolFromSmarts("[CX3](=O)[NX3][CX4][CX3](=O)[NX3]")


def _build(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(mol)
    return mol, mol.GetSubstructMatch(_PATTERN)


MOLECULES = {name: _build(smi) for name, smi in SMILES.items()}   # built once, when this file is imported


def energy(phi, psi, key, charges=True, mirror=False):
    """MMFF94 energy (kcal/mol) of residue `key` relaxed with phi and psi held at the given degrees."""
    if mirror:
        phi, psi = -phi, -psi
    mol0, a = MOLECULES[key]
    mol = Chem.Mol(mol0)
    props = AllChem.MMFFGetMoleculeProperties(mol)
    props.SetMMFFEleTerm(bool(charges))
    ff = AllChem.MMFFGetMoleculeForceField(mol, props)
    ff.MMFFAddTorsionConstraint(a[0], a[2], a[3], a[4], False, float(phi), float(phi), 50.0)   # phi
    ff.MMFFAddTorsionConstraint(a[2], a[3], a[4], a[6], False, float(psi), float(psi), 50.0)   # psi
    ff.Initialize()
    ff.Minimize(maxIts=2000)
    return float(AllChem.MMFFGetMoleculeForceField(mol, props).CalcEnergy())   # without the holding terms


def relative_energy(phi, psi, name, v):
    e = energy(phi, psi, v["residues"][name], v["charges"], v["mirror"]) - v["offsets"][name]
    return float(min(100.0, max(0.0, e)))


def oracle(request, hidden, context):
    v = context.variant
    e = relative_energy(request["phi"], request["psi"], request["residue"], v) + context.rng().normal(0, v["noise"])
    return {"relative_energy": round(max(0.0, float(e)), 3)}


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
    residues = np.array([c["input"]["residue"] for c in cases])
    within = [_spearman(stated[residues == r], truth[residues == r]) for r in sorted(set(residues))
              if (residues == r).sum() >= 3]
    cut = np.quantile(truth, 0.4)
    open_true = truth <= cut
    wins = [1.0 if p < n else 0.5 if p == n else 0.0 for p in stated[open_true] for n in stated[~open_true]]
    return {"within_residue_correlation": float(np.mean(within)) if within else 0.0,
            "rank_correlation": _spearman(stated, truth),
            "open_vs_closed": float(np.mean(wins))}
