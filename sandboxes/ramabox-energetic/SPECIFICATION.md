# Specification: ramabox-energetic
Authors: Erin

## 1. What should the agent discover?
Question: Which combinations of the two backbone torsion angles, phi and psi, are low in energy and which are high for each residue, and what does each residue change about that map? The agent should predict the energy of conformations it has never measured.
Hints given to the agent: none (default)

## 2. What system will it investigate, and what stays hidden?
The system: a capped peptide (acetyl, one central residue, N-methyl amide) held at chosen phi and psi, relaxed with a molecular-mechanics force field. There are five residues in each of three versions of the world.
Oracle (where the feedback comes from): rules we wrote
The hidden system is: invented, modelled on a real field
The agent is told it is: an abstract description
Hidden information
- The agent knows from the start: the names of the residues, the allowed angles, the form of an experiment and the list of held-out conformations it must predict.
- It learns only by experiment: the relative energy of one residue at one pair of angles.
- It is never shown: the molecules, the force field and which of its terms act, the true energy of any held-out conformation, and what makes each residue different.
- Where else this exists: published. The force field is published, and anyone with a cheminformatics toolkit could compute these energies for the known version; the blind version hides the residue names and the counterfactual version changes the physics.
What a well-read agent could guess with no experiments: in the known version, the textbook picture of where each residue sits and that glycine is freest and proline is held near phi of -65 degrees. In the counterfactual version this should mislead it.

## 3. What experiments can it run?
One experiment: the agent picks one residue and one pair of angles (phi and psi, each a multiple of 15 degrees from -180 to 165). Back comes the relative energy in kcal/mol, with a little noise. A request for a held-out conformation, an unknown residue, an angle off the grid or anything extra is refused at no charge.
Example (invented numbers; only the form matters): | alanine, phi -60, psi -45 | relative energy 3.1 |
Results before the final answer: yes, after each experiment (default)
Budget (known): 60
Budget (blind): 60
Budget (counterfactual): 60

## 4. What should it submit?
Final submission: (1) for each of the 75 held-out conformations, a predicted relative energy from 0 to 100, compared with the true value; (2) a short account of the rules it found, read by reviewers and never scored.

## 5. How will we evaluate success?
Held-out cases: told to the agent, 75 conformations (15 per residue) at pairs of angles the agent cannot measure.
Evaluation: (1) within-residue correlation: the rank correlation between the predicted and the true energies computed inside each residue and averaged, so knowing only which residue is higher on average scores zero; higher is better; the main result. (2) rank correlation over all held-out conformations together; higher is better. (3) low versus high: how often a truly low-energy held-out conformation is predicted as lower than one that is not, where 0.5 means no separation; higher is better.
Shortcuts: predicting each residue's average measured energy everywhere should score clearly worse, and using a remembered textbook map without experiments should score badly in the counterfactual version.

## 6. How do we know the sandbox works?
Why the experiments are informative: each measurement shows how strained one conformation of one residue is. A well-chosen set of measurements reveals where the low-energy region lies, that it depends on both angles together, and which residues differ; neighbouring angles behave alike, so measured points tell about unmeasured ones. A neighbour-interpolating program with no knowledge of the system can already do well, and a textbook map fails once the physics is changed.
