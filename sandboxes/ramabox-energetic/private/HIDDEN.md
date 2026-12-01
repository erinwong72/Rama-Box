# Hidden notes: RamaBox energetic
The hidden mechanism, in words: each residue is a capped peptide (acetyl, residue, N-methyl amide). One experiment
holds phi and psi at the requested angles, relaxes everything else with the MMFF94 force field (RDKit, fixed
starting structure) and reports the plain MMFF energy minus the lowest energy over the 24 x 24 angle grid for that
residue, capped at 100 kcal/mol, plus small noise (0.3). The five residues are glycine, alanine, proline, valine
and alanine before proline.
Worlds: known (real names, full force field); blind (same physics, residues coded F1 to F5 in a shuffled order);
counterfactual (residues coded G1 to G5 in another order, with the electrostatic term switched off and the angles
mirrored, as for a D-amino acid). Settings and offsets are in private/variants.json; held-out conformations (15 per
residue) and their noise-free truth in private/<variant>/cases.json.
What the system really is: a real force-field calculation, a model and not measured data.
