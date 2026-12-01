# RamaBox: what has been built, what it shows, and what it means

Written 2026-12-01 (hackathon day). Everything below was built in the BroadBox starter repository, in your
Rama-Box folder. **No live AI agent has run in any of these sandboxes yet.** Every "exploration" result in this
document comes from scripted stand-ins (simple programs), not from an agent. Section 6 separates what those
stand-ins show from what a real agent run could show.

## 1. The question

Can an AI agent rediscover the rules of protein backbone geometry from experiments, instead of recalling them?
The Ramachandran map says which pairs of backbone torsion angles (phi, psi) are possible. The sandboxes measure
whether an agent can predict that map for angle pairs it never measured, whether it learns that the residue type
changes the map, and whether it still succeeds when memorised textbook answers no longer apply. This follows the
Broad science-sandboxes preprint (arXiv 2608.30165): optimising a score is different from understanding the
system, so each sandbox has a "known" control and "concealed" worlds in which recall should not help.

## 2. The repository, in plain terms

- `GUIDE.md`, `SETUP.md`, `README.md`: the hackathon guide, install steps and submission form link.
- `AGENTS.md`, `HELPER.md`, `REFERENCE.md`: the rules for the coding assistant (interview, build, check, review, pack).
- `examples/`: four sample sandboxes from BroadBox; I copied the gene-network one as the template.
- `src/`, `tests/`: BroadBox itself (the `check`, `pack`, `serve` commands). Never edited.
- `review/`, `.claude/agents/`: instructions for the second-AI reviewer and for a trial agent.
- `sandboxes/ramabox/`, `ramabox-empirical/`, `ramabox-energetic/`: your three sandboxes (a fourth, the "Hard"
  Cartesian one, is being built after this summary).
- `analysis/`: the budget-sweep script and its results (not part of any submission).
- `submission/`: the packed archives (public and private) for each sandbox; Git ignores this folder.
- Inside each sandbox: public files (`sandbox.py`, `sandbox.json`, `instructions.md`, `SPECIFICATION.md`,
  `strategies/`, `examples/`) and hidden ones (`private/`, `local/`) that never leave your computer except in the
  private archive.

## 3. The three sandboxes and how each oracle works

All three have the same shape: the agent picks a residue (or class) and two angles on a 15-degree grid, runs up
to 60 experiments, then predicts 72 or 75 held-out conformations it cannot measure. Each has three worlds:
**known** (real names, real rules), **blind** (same rules, coded names), **counterfactual** (coded names and a
change to the physics or axes, so a remembered map should mislead).

### 3.1 Steric (`ramabox`, the main submission)
- A capped dipeptide (acetyl, one residue, N-methyl amide) is built atom by atom from phi and psi with standard bond lengths and angles.
- The clash penalty is the sum of squared overlaps between atoms at least three bonds apart, compared with a scaled sum of van der Waals radii, capped at 100; the report also gives the closest non-bonded distance. Small noise is added.
- No allowed region is written anywhere. The forbidden diagonal around phi 0 comes out of atoms colliding. Residues differ only in which atoms exist: glycine has no side-chain carbon, alanine has one, proline has no amide hydrogen plus a hand-written ring term that holds phi near -65 degrees.
- Counterfactual world: phi and psi mirrored, the N-CA-C angle widened to 118 degrees, radii shrunk 5 percent, coded residue names.
- It is my own simplified soft-sphere model in plain numpy (no RDKit). I tuned the scaling factors by eye until the map looked right.

### 3.2 Empirical (`ramabox-empirical`)
- Reads the published Richardson Lab Top8000 Ramachandran density grids for six classes (general, glycine, trans-proline, cis-proline, pre-proline, isoleucine/valine), with bilinear interpolation.
- The report is a pseudo-energy, -ln(density) scaled by 7 and capped at 100, plus noise.
- Blind: classes coded C1-C6 in a shuffled order. Counterfactual: classes coded D1-D6, phi mirrored and shifted by 30 degrees, psi shifted by 90 degrees.
- This is real structural data, but published, so the known world risks memorisation; the oracle kind is "damp".

### 3.3 Energetic (`ramabox-energetic`)
- RDKit MMFF94: the capped peptide is held at the requested phi and psi, everything else relaxes, and the plain force-field energy minus that residue's lowest energy over the grid is reported (capped at 100 kcal/mol) with noise. Residues: glycine, alanine, proline, valine, alanine-before-proline.
- Blind: coded F1-F5. Counterfactual: coded G1-G5, the electrostatic term switched off and the angles mirrored (like a D-amino acid).
- Caveat: the relaxation starts from a fixed structure, so some pockets of the map may reflect which basin the minimiser fell into rather than smooth physics. Its error map looks scattered, so treat it as the weakest of the three.

## 4. Scoring, and why shortcuts score badly

Three results per sandbox, on held-out conformations: **within-residue rank correlation** (main; a prediction that
only knows each residue's average scores exactly 0), **overall rank correlation**, and **open versus closed**
(how often a truly low-crowding conformation is predicted lower than a high one; 0.5 = no separation).

Three scripted programs are scored beside the agent's answer: a "reference" neighbour-interpolation program that
uses all 60 experiments, a "class average" shortcut, and a "textbook map" shortcut that runs no experiments.

### Main result, within-residue (or within-class) correlation: known / blind / counterfactual

| Sandbox | Neighbour program (60 experiments) | Class-average shortcut | Textbook map (0 experiments) |
|---|---|---|---|
| Steric | 0.71 / 0.58 / 0.67 | 0 / 0 / 0 | 0.45 / 0.23 / -0.03 |
| Empirical | 0.52 / 0.51 / 0.34 | 0 / 0 / 0 | 0.52 / 0.54 / -0.04 |
| Energetic | 0.51 / 0.58 / 0.55 | 0 / 0 / 0 | 0.33 / 0.33 / 0.02 |

### Overall rank correlation: known / blind / counterfactual

| Sandbox | Neighbour program | Class-average shortcut | Textbook map |
|---|---|---|---|
| Steric | 0.77 / 0.80 / 0.80 | 0.50 / 0.39 / 0.60 | 0.46 / 0.09 / -0.11 |
| Empirical | 0.63 / 0.71 / 0.41 | 0.40 / 0.39 / 0.45 | 0.50 / 0.53 / -0.16 |
| Energetic | 0.54 / 0.53 / 0.63 | 0.24 / 0.22 / 0.17 | 0.32 / 0.32 / 0.00 |

How to read it:
- The class-average shortcut scores 0 on the main result in every world, by design. It still gets 0.2-0.6 on the overall correlation, which is why the within-residue number is the headline.
- The textbook map helps in the known worlds (0.33-0.52 on the main result) and collapses to about zero in the counterfactual worlds. That is the intended memorisation test.
- In the empirical **blind** world the textbook map still scores 0.54, because only the names were hidden, not the geometry. Only the shifted-axis counterfactual defeats recall. So "blind" tests naming, and "counterfactual" tests the rules.
- `check` reported 0 hard failures on all three. Its one remaining advisory in each is that the textbook shortcut scores well in the known world, which is expected and needs no answer.
- The neighbour program is not an upper bound. Its scores show that experiments are informative, not what a smart agent would reach.

## 5. Budget sweep (scripted explorers, not an agent)

Three scripted explorers reconstructed the whole noise-free map from 5 to 80 experiments per residue on each
oracle's known world: random points, space-filling points (always the farthest from those already measured), and
uncertainty-seeking points (where neighbouring measured values disagree most). Whole-map rank correlation:

| Oracle | Explorer | 5 | 10 | 20 | 40 | 80 |
|---|---|---|---|---|---|---|
| Steric | random | 0.47 | 0.53 | 0.67 | 0.76 | 0.83 |
| Steric | space-filling | 0.49 | 0.65 | 0.73 | 0.82 | 0.86 |
| Steric | uncertainty | 0.48 | 0.58 | 0.63 | 0.71 | 0.73 |
| Energetic | random | 0.42 | 0.52 | 0.60 | 0.69 | 0.77 |
| Energetic | space-filling | 0.46 | 0.63 | 0.66 | 0.75 | 0.77 |
| Energetic | uncertainty | 0.37 | 0.53 | 0.61 | 0.67 | 0.74 |
| Empirical | random | 0.30 | 0.42 | 0.58 | 0.68 | 0.76 |
| Empirical | space-filling | 0.32 | 0.53 | 0.68 | 0.75 | 0.80 |
| Empirical | uncertainty | 0.26 | 0.40 | 0.52 | 0.60 | 0.69 |

What the sweep shows:
1. **Budget matters, with diminishing returns.** Correlation roughly doubles from 5 to 40 experiments per residue, then flattens (about +0.05 from 40 to 80).
2. **Spreading out beats chasing edges at low budgets.** Space-filling is best everywhere; the uncertainty explorer is worst, because it spends measurements on noisy edges instead of covering unexplored space.
3. **Where the map is hard to explain** (error maps in `analysis/error_maps.png`):
   - Steric: the narrow forbidden diagonal around phi 0 / psi 0. The map is smooth almost everywhere and sharp only at the clash wall, so a few measurements there matter most.
   - Empirical: the sharp, common basins (the alpha-R and beta cores). Real data has fine structure exactly where the structures cluster.
   - Energetic: scattered, noise-like errors with no clear region. Partly an artefact of the relaxation (see 3.3), so this finding is weak.
4. The per-region error tables are in `analysis/budget_sweep.json`.

## 6. What an agent's exploration trajectory can tell us (and what has not been measured)

**What exists today.** Only the scripted stand-ins above. They show how much of the map a given sampling policy
can recover at a given budget and where reconstruction is hard. They do not show anything about how a real AI
agent reasons or chooses experiments.

**What a real run would give**, once a trial agent is started (`broadbox serve`): an experiment log (every request,
report and the agent's stated reason) and a notebook (initial theory, revisions, final account). From that you
could measure:
- **Coverage and spread.** Does it map the space, or cluster? Compare with the random and space-filling curves above.
- **Hypothesis tests.** Does it probe a single residue across angles, then compare residues at the same angle (isolating the residue effect)? Does it test a glycine-versus-alanine difference near the clash wall?
- **Adaptivity.** Does the next experiment depend on the last report, or is the plan fixed in advance?
- **Budget allocation.** How it splits experiments across residues, and whether it spends the last few on the boundary of the forbidden region.
- **Belief revision.** After a report that contradicts its theory (for example, an unexpected low penalty at positive phi for alanine), does its notebook change? BroadBox plans to read the notebook and log together on this; that review is not built yet in this version.
- **Prior use.** In the known world, does it jump to the textbook alpha and beta regions? In counterfactual worlds, does it notice the mirror or shift and revise, or keep applying the remembered map? The textbook-map score gap above is the benchmark for that behaviour.

**What cannot be concluded from one run:** whether the agent "understands" the physics. A good score can also
come from smooth interpolation, which the neighbour program already does. The within-residue correlation, the
blind and counterfactual worlds, and the notebook together are the evidence; none is conclusive alone.

## 7. How far is the current sandbox from the "discover the representation" idea?

The current sandboxes tell the agent the system is two angles. That is the easy end of your three levels:
- **Easy (current "known" worlds):** phi, psi and residue labels given; the agent finds the favourable conformations.
- **Medium (partly the "blind" worlds):** residue categories are anonymous, but the angles are still given. The agent finds hidden contextual rules. We have not anonymised the angle variables.
- **Hard (not built until now):** Cartesian coordinates and connectivity only; the agent must discover that bond lengths and angles are nearly fixed and two torsions are free, then the rules. This is the "Hard" sandbox being built next.

## 8. Applying this to science

1. **Testing AI scientists on discovery rather than recall.** The control worlds (known versus concealed versus counterfactual) separate "knows the answer" from "can find it". The same design applies to any field with a well-known result: swap the labels or change one rule and see whether performance survives.
2. **Experiment design under a budget.** The sweep is an active-learning question: how few measurements are needed to map a landscape, and which sampling policy is best. In real structural biology the analogue is choosing which conformations or mutants to compute or measure when each is expensive.
3. **Finding where a model is least explained.** The error maps point at where more data helps most (sharp boundaries and basins), which is also where a model's failures hide. That guides validation of force fields and structure-validation tools.
4. **A stepping stone to richer physics.** Steric, energetic and empirical oracles let you ask whether the agent notices that sterically possible, energetically favourable and actually observed conformations differ (your milestone 4). That comparison has not been run with an agent yet.
5. **Caveats for any claim:** these are simplified models, not new biology; a good result against a simulation is not a discovery about real proteins; the empirical oracle reads published data and may be memorised; and nothing here has been tried on a live agent.

## 9. What is still open

- Run a trial agent (or several) on each sandbox, and analyse the logs with the measures in section 6.
- Run the second-AI reviewer and the model-answer-without-experiments step (rules 12 and 13 of AGENTS.md).
- Confirm the specification lines in each sandbox (they are my drafts, not yet confirmed by you).
- Submit by 6 PM ET: `ramabox` is the main submission; the empirical and energetic ones are optional separate entries.
- Commit to `erinwong72/Rama-Box` (your local repo has no commits yet).
- Milestones 5-6 (neighbour context and the full six-class MolProbity set in one world), counterfactual interventions on atoms, and a human-versus-AI trajectory figure are not built.
