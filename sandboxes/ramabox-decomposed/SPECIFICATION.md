# Specification: ramabox-decomposed
Authors: Erin

## 1. What should the agent discover?
Question: Which parts make up the energy of a short peptide at each pair of backbone angles, how each part depends on the angles and on the residue, and which hidden knob and channel belongs to which part? The agent should learn how crowding, charge interactions and bond twisting each shape the energy map, and predict the energy of shapes it never tried, including at knob settings it never used.
Hints given to the agent: none (default)

## 2. What system will it investigate, and what stays hidden?
The system: five capped single-residue peptides held at two backbone angles. An experiment returns the relaxed total energy and, in a more expensive assay, three separate channels of it. Three knobs scale three hidden parts of the energy.
Oracle (where the feedback comes from): rules we wrote
The hidden system is: invented, modelled on a real field
The agent is told it is: an abstract description
Hidden information
- The agent knows from the start: the names of the residues, the form of an experiment, the held-out lists, and the list of parts it may name in its mapping.
- It learns only by experiment: the energies and channels at the angles and knob settings it tries.
- It is never shown: which knob scales which part, which channel reports which part, the channel scales, the true energy of any held-out case, and in the counterfactual version how the physics was changed.
- Where else this exists: published. Backbone energy maps and the split of a force field into its terms are textbook knowledge; the blind and counterfactual versions code the residue names and the counterfactual one also changes the physics.
What a well-read agent could guess with no experiments: in the known version, which residue is proline or glycine and where the broad allowed regions lie. It cannot guess the knob or channel order, which differs between versions.

## 3. What experiments can it run?
One experiment: choose a residue, two angles (multiples of 15 degrees), an assay (total or decomposed) and three knob settings (0, 0.5, 1, 1.5 or 2). The oracle relaxes the structure and returns the total energy, and with the decomposed assay three channels. A total assay costs 1 credit, a decomposed assay 3, and moving any knob away from 1 adds 2. A request that names a held-out case is refused at no charge.
Example (invented numbers; only the form matters): | glycine, phi -60, psi -45, total assay, knobs 1 1 1 | total energy 3.2 |
Results before the final answer: yes, after each experiment (default)
Budget: 100

## 4. What should it submit?
Final submission: (1) a predicted total energy for each held-out conformation at the knob settings listed with it (40 percent at the standard settings, 60 percent at other settings, two thirds of those with two knobs moved); (2) which part of the energy each of the three channels and each of the three knobs stands for; (3) a short account of how it decided, read by reviewers and never scored.

## 5. How will we evaluate success?
Held-out cases: told to the agent, 100 conformations (20 per residue): 8 per residue at the standard knob settings, 4 with one knob moved and 8 with two knobs moved (40 standard, 20 one-knob, 40 two-knob), spread over the angle grid.
Evaluation: (1) within-residue rank correlation between predicted and true total energy over all 100 held-out conformations at their listed knob settings; the main result, so that knowing only which residue is higher on average scores zero. (2) mapping accuracy: the share of six parts of the mapping that are right. (3) the same correlation over the standard-knob cases only and over the other-knob cases only. (4) overall rank correlation and open versus closed, supporting.
Shortcuts: predicting each residue's average; never using the knobs or the decomposed assay, which cannot predict the other-knob half and cannot score on mapping; spending the credits on knob settings at too few angles; and guessing the mapping from the order of the list. All should score clearly worse than a balanced use of the knobs, the channels and the angle map.

## 6. How do we know the sandbox works?
Why the experiments are informative: moving a knob changes the total and, in a decomposed assay, exactly one channel in proportion, which ties each knob to a channel; the shape of a channel over the angle map (always repulsive, long-ranged and signed, or smooth and periodic) hints at the part it is. Maps of the total at a few angles per residue predict the held-out conformations.
