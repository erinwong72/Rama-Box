# Hidden notes: RamaBox
The hidden mechanism, in words: the report is a steric clash penalty for a capped dipeptide (acetyl, one residue,
N-methyl amide) built atom by atom from phi and psi with standard bond lengths and angles. Atoms three bonds apart
or more are compared; overlap beyond a scaled sum of radii is squared and summed. No allowed region is written
anywhere. The residue changes which atoms exist: glycine has no side chain atom, proline has no amide hydrogen and a
ring that holds phi near -65 degrees (a penalty outside a window), alanine has a side chain atom that crowds the
carbonyl for positive phi.
Worlds: known (real names, real physics: tau 111, standard radii); blind (same physics, residues coded X1 proline-like,
X2 glycine-like, X3 alanine-like); counterfactual (coded Z1 alanine-like, Z2 glycine-like, Z3 proline-like, with the
whole map mirrored through the origin, the N-CA-C angle 118 degrees and every radius scaled by 0.95).
The hidden settings (angle, scales, ring window, noise) are in private/variants.json. Held-out cases and their
noise-free true penalties are in private/<variant>/cases.json, 24 conformations per residue.
What the system really is: the known world is real chemistry in a simplified soft-sphere model, not real data; the
counterfactual world is invented. The penalty is capped at 100.
