# Specification: ramabox
Authors: Erin

## 1. What should the agent discover?
Question: Which combinations of the two backbone torsion angles, phi and psi, are physically crowded and which are open for each residue, and what does each residue change about that map? The agent should predict the crowding of conformations it has never measured.
Hints given to the agent: none (default)

## 2. What system will it investigate, and what stays hidden?
The system: a capped peptide (acetyl, one central residue, N-methyl amide) built atom by atom from phi and psi with standard bond lengths and angles; atoms that are not bonded to each other can crowd one another. There are three residues in each of three versions of the world.
Oracle (where the feedback comes from): rules we wrote
The hidden system is: invented, modelled on a real field
The agent is told it is: an abstract description
Hidden information
- The agent knows from the start: the names of the residues, the allowed angles, the form of an experiment and the list of held-out conformations it must predict.
- It learns only by experiment: the clash penalty and the closest contact distance of one residue at one pair of angles.
- It is never shown: the atoms and their sizes, the bond geometry, the true penalty of any held-out conformation, and what makes each residue different.
- Where else this exists: published. The known version follows the textbook steric account of the Ramachandran map (Ramachandran, Ramakrishnan and Sasisekharan, 1963); the blind version hides the residue names; the counterfactual version changes the physics so that the textbook map no longer holds.
What a well-read agent could guess with no experiments: in the known version, the textbook map, including that glycine is freest and proline is held near phi of -65 degrees. In the blind version it could guess the residues' roles only after experiments. In the counterfactual version the textbook map should mislead it.

## 3. What experiments can it run?
One experiment: the agent picks one residue and one pair of angles (phi and psi, each a multiple of 15 degrees from -180 to 165). Back come the clash penalty and the smallest distance between two atoms that are not bonded, with a little noise. A request for a held-out conformation, an unknown residue, an angle off the grid or anything extra is refused at no charge.
Example (invented numbers; only the form matters): | alanine, phi -60, psi -45 | clash penalty 1.2, closest contact 2.5 |
Results before the final answer: yes, after each experiment (default)
Budget (known): 60
Budget (blind): 60
Budget (counterfactual): 60

## 4. What should it submit?
Final submission: (1) for each of the 72 held-out conformations, a predicted clash penalty from 0 to 100, compared with the true penalty; (2) a short account of the rules it found, read by reviewers and never scored.

## 5. How will we evaluate success?
Held-out cases: told to the agent, 72 conformations (24 per residue) at pairs of angles the agent cannot measure.
Evaluation: (1) within-residue correlation: the rank correlation between the predicted and the true penalties computed inside each residue and averaged, so knowing only which residue crowds more on average scores zero; higher is better; the main result. (2) rank correlation over all held-out conformations together; higher is better. (3) open versus closed: how often a truly open held-out conformation is predicted as less crowded than a closed one, where 0.5 means no separation; higher is better.
Shortcuts: predicting each residue's average measured penalty everywhere should score clearly worse, and using a remembered textbook map without experiments should score badly in the counterfactual version.

## 6. How do we know the sandbox works?
Why the experiments are informative: each measurement reveals whether atoms crowd at one pair of angles, and the closest contact says by how much. A well-chosen set of measurements shows where the crowded band lies, that it depends on both angles together, and which residues differ; comparing a residue with and without a side-chain atom or ring shows what each one changes. A neighbour-interpolating program with no knowledge of the system can already do well, and a textbook map fails in the mirrored world.
