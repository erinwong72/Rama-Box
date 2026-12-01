# Hidden notes: RamaBox Hard (Cartesian)
The hidden mechanism, in words: the molecule is the capped dipeptide Ac-Ala-NMe with every hydrogen, given as atoms,
bonds and starting coordinates. One experiment rotates the smaller side of each listed bond about that bond, applies
the rotations in bond order to the starting coordinates, and reports the new coordinates, a clash penalty (squared
overlaps between atoms at least three bonds apart, against a scaled sum of van der Waals radii) and a strain
penalty (40 times 1 plus cosine of each amide torsion, so zero for planar trans and 80 for cis), plus noise (0.15).
Only two rotations are free and matter for the crowding: the two backbone bonds, N-CA (b1, "phi") and CA-C (b2,
"psi"). The two amide bonds (b3, b6) are stiff. The methyl bonds (b5, b8, b12) spin a methyl and change the crowding
a little. Bonds to a terminal atom (the carbonyl oxygens and every hydrogen) change nothing. The true penalty for
held-out rotation lists is the noise-free total.
Worlds: known (element symbols, real geometry); blind (same geometry, atom types coded T1 to T4); counterfactual
(atom types coded U1 to U4, N-CA-C angle 118 degrees, mirrored geometry, radii scaled by 0.95). Settings are in
private/variants.json; held-out lists (72 per world) and their truth are in private/<variant>/cases.json.
What the system really is: invented, modelled on real chemistry; not measured data.
