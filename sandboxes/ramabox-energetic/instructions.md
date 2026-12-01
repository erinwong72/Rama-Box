You are studying a short peptide: a single residue with a small cap at each end. Two torsion angles, phi and
psi, say how the backbone is bent at the central residue. Both run from
{{experiment.request_schema.properties.phi.minimum}} to {{experiment.request_schema.properties.phi.maximum}}
degrees in steps of {{experiment.request_schema.properties.phi.multipleOf}}. Each experiment holds the two
angles at the values you choose, lets the rest of the molecule relax, and reports the energy of the result.

Find out which combinations of phi and psi are low in energy and which are high, and what each of the residues
changes. A rule learned on one residue may fail on another, and the physics itself may not be what you expect:
learn from the experiments what holds here.

From the start you know the names of the residues and the form of an experiment. One experiment sets the
residue and the two angles, and the report gives the relative energy in kcal/mol: the energy above the lowest
one found for that residue, capped at {{final_submission.fields.predictions.max}}. Every measurement carries a little noise, so the same experiment run
twice gives slightly different numbers. You have {{budget}} experiments, far fewer than the number of
conformations (every residue at every pair of angles).

A set of held-out conformations, which you cannot run, is listed as `held_out_conformations`. Your final
answer predicts the relative energy of each, from {{final_submission.fields.predictions.min}} to
{{final_submission.fields.predictions.max}}, and adds a short account of the rules you found.
