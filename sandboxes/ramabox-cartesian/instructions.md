You are studying a small molecule. You are given its atoms (with their types), its bonds, and the Cartesian
coordinates of every atom in a starting geometry, all in the lists `atoms`, `bonds`, `bond_ids` and
`start_coordinates`. You are not told how the molecule can move.

You can rotate parts of the molecule. One experiment lists up to eight rotations: each names a bond and an angle,
any whole number of degrees from {{experiment.request_schema.properties.rotations.items.properties.degrees.minimum}} to {{experiment.request_schema.properties.rotations.items.properties.degrees.maximum}}, and turns the smaller side of that
bond about the bond. The rotations are applied in any order to the starting coordinates (an empty list gives
back the starting molecule). The report gives the new coordinates of every atom, a clash penalty (how badly
atoms that are not bonded to each other crowd one another), a strain penalty, and their total capped at
{{final_submission.fields.predictions.max}}. Every measurement carries a little noise, so the same experiment run twice gives slightly different
numbers. You have {{budget}} experiments.

Find out what governs the molecule's shapes: which bonds matter, which are stiff or free, and how the penalty
depends on them. Do not assume the molecule behaves as you may remember: learn from the experiments what holds
here.

A set of held-out rotation lists, which you cannot run, is listed as `held_out_geometries`. Your final answer
predicts the total penalty of each, from {{final_submission.fields.predictions.min}} to {{final_submission.fields.predictions.max}}, and adds a short account of what you found.
