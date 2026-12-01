# Specification: ramabox-cartesian
Authors: Erin

## 1. What should the agent discover?
Question: Which of a molecule's bonds can turn freely and which are stiff, how few of them dominate how its atoms crowd, and what penalty each shape of the molecule carries? The agent should discover the useful way to describe the molecule's shapes, then predict the penalty of shapes it never made.
Hints given to the agent: none (default)

## 2. What system will it investigate, and what stays hidden?
The system: a small molecule given as a list of atoms with their types, its bonds and the starting Cartesian coordinates of every atom. Rotating a bond turns the smaller side of the molecule about it, and the oracle reports the new coordinates, a crowding penalty between atoms that are not bonded and a strain penalty for twisting the stiff bonds.
Oracle (where the feedback comes from): rules we wrote
The hidden system is: invented, modelled on a real field
The agent is told it is: the real thing, with coded names
Hidden information
- The agent knows from the start: the atoms and their types, the bonds, the starting coordinates, the allowed rotations, and the held-out lists of rotations it must predict.
- It learns only by experiment: the new coordinates and the penalties after chosen rotations.
- It is never shown: the atom sizes, the contact and strain rules, that only a few bonds matter, the true penalty of any held-out list, and in the counterfactual version how the geometry was changed.
- Where else this exists: published. The molecule and the idea that two backbone rotations organise its shapes are textbook knowledge; the blind and counterfactual versions hide the atom types and the counterfactual one also changes the geometry.
What a well-read agent could guess with no experiments: in the known version, that the molecule is a small peptide and that two backbone bonds are the free ones. In the blind and counterfactual versions the types are coded, so this is harder to apply.

## 3. What experiments can it run?
One experiment: the agent lists up to eight rotations, each a bond and an angle (any whole number of degrees from -180 to 179). The oracle applies them to the starting coordinates and returns the new coordinates, a clash penalty, a strain penalty and their total with a little noise. A rotation list that names an unknown bond, an angle that is not a whole number of degrees, more than eight rotations or anything extra is refused at no charge, as is a held-out list.
Example (invented numbers; only the form matters): | rotate b1 by 30 and b2 by -45 | clash 1.2, strain 0, total 1.2, and the new coordinates |
Results before the final answer: yes, after each experiment (default)
Budget (known): 80
Budget (blind): 80
Budget (counterfactual): 80

## 4. What should it submit?
Final submission: (1) for each of the 72 held-out rotation lists, a predicted total penalty from 0 to 100, compared with the true value; (2) a short account of what it found, read by reviewers and never scored.

## 5. How will we evaluate success?
Held-out cases: told to the agent, 72 rotation lists that turn the two backbone bonds to angles that sit between the usual 15-degree steps, the stiff bonds a little, the methyl bonds freely and one irrelevant bond.
Evaluation: (1) rank correlation between the predicted and the true total penalties over the held-out lists; higher is better; the main result. (2) open versus closed: how often a truly low-penalty held-out list is predicted lower than a higher one, where 0.5 means no separation; higher is better.
Shortcuts: fitting the penalty directly to the raw coordinates, without finding which rotations matter, should score clearly worse than finding the two free rotations and mapping them.

## 6. How do we know the sandbox works?
Why the experiments are informative: rotating each bond once shows which bonds move the molecule, which strain it and which leave it unchanged. Turning the few free bonds together then reveals where atoms collide. The molecule's shapes depend on only two of its rotations, so a short map of those two predicts the rest; a plain fit to coordinates has to learn a curved landscape from too few examples.
