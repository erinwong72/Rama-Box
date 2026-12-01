You are studying the backbone of a short peptide: a single residue with a small cap at each end. Two torsion
angles, phi and psi, say how the backbone is bent at the central residue. Both run from {{experiment.request_schema.properties.phi.minimum}} to {{experiment.request_schema.properties.phi.maximum}} degrees in
steps of {{experiment.request_schema.properties.phi.multipleOf}}. The structure is built atom by atom from the two angles, and atoms that are not bonded to each
other can crowd one another.

Find out which combinations of phi and psi are crowded and which are open, and what each of the residues
changes. Atoms may crowd in ways that depend on the residue, so a rule learned on one residue may fail on
another.

From the start you know the names of the residues and the form of an experiment. One experiment sets the
residue and the two angles, and the report gives the clash penalty (zero means no crowding, more means more)
and the smallest distance in angstroms between two atoms that are not bonded to each other. Every measurement
carries a little noise, so the same experiment run twice gives slightly different numbers. You have {{budget}}
experiments, far fewer than the number of conformations (every residue at every pair of angles).

A set of held-out conformations, which you cannot run, is listed as `held_out_conformations`. Your final
answer predicts the clash penalty of each, from {{final_submission.fields.predictions.min}} to {{final_submission.fields.predictions.max}}, and adds a short account of the rules you found.
