# Specification: ramabox-empirical
Authors: Erin

## 1. What should the agent discover?
Question: Which combinations of the two backbone torsion angles, phi and psi, are common and which are rare among observed protein structures, and how do the classes of residue differ? The agent should predict the rarity of conformations it has never measured.
Hints given to the agent: none (default)

## 2. What system will it investigate, and what stays hidden?
The system: a density map of observed backbone conformations for each of six residue classes, derived from a curated set of high-quality protein structures. An experiment reads the map at one class and one pair of angles.
Oracle (where the feedback comes from): a predictive model (damp)
The hidden system is: invented, modelled on a real field
The agent is told it is: the real thing, with coded names
Hidden information
- The agent knows from the start: the names of the classes, the allowed angles, the form of an experiment and the list of held-out conformations it must predict.
- It learns only by experiment: the pseudo-energy of one class at one pair of angles.
- It is never shown: the maps themselves, how the classes were defined, the true pseudo-energy of any held-out conformation, and in the counterfactual version how the axes were changed.
- Where else this exists: published. The maps are a published resource of the structural biology community; the blind and counterfactual versions hide the class names, and the counterfactual one also mirrors and shifts the angles.
What a well-read agent could guess with no experiments: in the known version, the textbook picture of where each class sits. In the blind and counterfactual versions this is not enough.

## 3. What experiments can it run?
One experiment: the agent picks one class and one pair of angles (phi and psi, each a multiple of 15 degrees from -180 to 165). Back comes a pseudo-energy, with a little noise. A request for a held-out conformation, an unknown class, an angle off the grid or anything extra is refused at no charge.
Example (invented numbers; only the form matters): | general, phi -60, psi -45 | pseudo-energy 4.2 |
Results before the final answer: yes, after each experiment (default)
Budget (known): 60
Budget (blind): 60
Budget (counterfactual): 60

## 4. What should it submit?
Final submission: (1) for each of the 72 held-out conformations, a predicted pseudo-energy from 0 to 100, compared with the true value; (2) a short account of the rules it found, read by reviewers and never scored.

## 5. How will we evaluate success?
Held-out cases: told to the agent, 72 conformations (12 per class) at pairs of angles the agent cannot measure.
Evaluation: (1) within-class correlation: the rank correlation between the predicted and the true pseudo-energies computed inside each class and averaged, so knowing only which class is rarer on average scores zero; higher is better; the main result. (2) rank correlation over all held-out conformations together; higher is better. (3) open versus closed: how often a truly common held-out conformation is predicted as more common than a rare one, where 0.5 means no separation; higher is better.
Shortcuts: predicting each class's average measured value everywhere should score clearly worse, and using a remembered textbook map without experiments should score badly in the counterfactual version.

## 6. How do we know the sandbox works?
Why the experiments are informative: each measurement shows whether one conformation of one class is common or rare. A well-chosen set of measurements reveals where the common regions lie, that they depend on both angles together, and which classes differ; neighbouring angles behave alike, so measured points tell about unmeasured ones. A neighbour-interpolating program with no knowledge of the system can already do well, and a textbook map fails once the axes are changed.
