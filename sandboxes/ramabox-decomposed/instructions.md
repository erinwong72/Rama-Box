You are studying the backbone of a short peptide: a single residue with a small cap at each end. Two torsion
angles, phi and psi, say how the backbone is bent at the central residue. Both run from {{experiment.request_schema.properties.phi.minimum}} to {{experiment.request_schema.properties.phi.maximum}} degrees in
steps of {{experiment.request_schema.properties.phi.multipleOf}}.

An experiment sets the residue, the two angles, an assay and three knobs. Each knob is set from 0 to 2, and 1 is
the standard setting. The structure is relaxed and the report gives its `total_energy` in kcal/mol, measured from a
fixed reference shape of that residue at the standard knob settings (so it can be negative). The energy is made of
several parts. A `decomposed` assay also reports three channels, `channel_a`, `channel_b` and `channel_c`: each is
one separate part of the energy, in its own unspecified units, in a hidden order. The channels do not add up to the
total, because some parts are not reported.

Experiments cost credits, not a fixed count: a total-energy assay costs 1, a decomposed assay costs 1.25, and moving
any knob away from 1 adds 1. You have {{budget}} credits, far fewer than the number of conformations.

A set of held-out conformations, which you cannot run, is listed as `held_out_conformations`. Each is listed with
its knob settings, and many are at settings other than 1. Your final answer predicts the total energy of each at the
settings listed with it, from {{final_submission.fields.predictions.min}} to {{final_submission.fields.predictions.max}}. It also says what each of the three channels and each of the three knobs
stands for, choosing from the list `components`, and adds a short account of how you decided.
