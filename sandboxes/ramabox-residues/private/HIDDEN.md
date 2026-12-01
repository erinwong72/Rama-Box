# Hidden notes: RamaBox Hard (Cartesian)
The hidden mechanism, in words: each variant is a capped dipeptide Ac-X-NMe with every hydrogen, X = alanine (known), glycine, serine, valine, aspartic acid, phenylalanine (molecule_b to molecule_f; atom types coded T1 to T4), given as atoms,
bonds and starting coordinates. One experiment rotates the smaller side of each listed bond about that bond, applies
the rotations in bond order to the starting coordinates, and reports the new coordinates, a clash penalty (squared
overlaps between atoms at least three bonds apart, against a scaled sum of van der Waals radii) and a strain
penalty (40 times 1 plus cosine of each amide torsion, so zero for planar trans and 80 for cis), plus noise (0.15).
The free rotations that matter for the crowding are the two backbone bonds, N-CA (b1, "phi") and CA-C (b2, "psi") plus the side-chain heavy-atom bonds (chi), none for glycine. The two amide bonds (b3, b6) are stiff. The methyl bonds (b5, b8, b12) spin a methyl and change the crowding
a little. Bonds to a terminal atom (the carbonyl oxygens and every hydrogen) change nothing. The true penalty for
held-out rotation lists is the noise-free total.
Variants: one molecule each (known = alanine with real element symbols; molecule_b to molecule_f with coded atom types, same geometry and rules). Settings are in private/variants.json; held-out lists (72 per variant) and their truth are in private/<variant>/cases.json.
What the system really is: invented, modelled on real chemistry; not measured data.
