# Hidden notes: RamaBox decomposed
The hidden mechanism, in words: each residue is a capped peptide (Ac-X-NMe) relaxed with MMFF94 (RDKit) while phi and psi are held.
The relaxed energy splits into a fixed part (bond stretch, angle bend, stretch-bend, out-of-plane; cannot be tuned)
and three tunable parts: van der Waals ("steric"), electrostatic (which holds the hydrogen-bond and charge
effects) and torsion. Knob j multiplies one part (per variant, see knob_part in variants.json: 0 steric,
1 electrostatic, 2 torsional); the structure is relaxed under the scaled energy, so knobs change shapes too.
A decomposed assay reports the three scaled parts, each times a per-variant factor (channel_scale) in a hidden
order (channel_part), with noise 0.1. The total is relative to the same residue at phi -75, psi 150, standard knobs,
compressed above 20 kcal/mol (20 + 20 ln(e/20)), noise 0.3.
Variants: known (real residue names), blind (coded F1-F5), counterfactual (coded G1-G5, mirrored angles,
dielectric constant 4). Knob and channel orders differ per variant. Cost: 1 total, 1.25 decomposed, +1 if any knob != 1; budget 100 credits.
Held-out: 100 conformations per variant (20 per residue): 40 at standard knobs, 20 with one knob moved, 40 with two knobs moved (values 0 or 2); all in the main score.
Mapping key: knob_part and channel_part in private/variants.json (indices into COMPONENTS in sandbox.py).
This is an invented, modelled system (a force field), not measured data.
