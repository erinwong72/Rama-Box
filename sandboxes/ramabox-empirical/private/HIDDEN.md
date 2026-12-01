# Hidden notes: RamaBox empirical
The hidden mechanism, in words: the report is a pseudo-energy, -ln of the observed density of backbone conformations
for a residue class, times a scale and capped at 100, read from the published Top8000 Ramachandran contour grids
(Richardson Lab, github.com/rlabduke/reference_data) by bilinear interpolation, plus small noise. The six classes are
general, glycine, trans-proline, cis-proline, pre-proline and isoleucine/valine. Nothing is computed from atoms.
Worlds: known (real class names, real axes); blind (same maps, classes coded C1 to C6 in a shuffled order);
counterfactual (classes coded D1 to D6 in another order, with phi mirrored and shifted by 30 degrees and psi shifted
by 90 degrees, so a remembered map no longer sits where it should). Settings are in private/variants.json and the
grids in private/grids.npz. Held-out conformations (12 per class) and their noise-free truth are in
private/<variant>/cases.json.
What the system really is: real protein structural data (a database of observed conformations), summarised as maps.
