# RamaBox

RamaBox is a set of science sandboxes, built for the Broad Institute's BroadBox hackathon by Erin Wong and Chloe Lee.

It asks whether an AI agent can **discover** the rules of protein backbone geometry by running experiments, rather than recall them based on learned priors during training.

The Ramachandran map says which pairs of backbone torsion angles (phi, psi) a residue can adopt. It was first
explained by steric exclusion (Ramachandran, Ramakrishnan and Sasisekharan, 1963); later work added residue-specific
effects, neighbour effects and electrostatics. RamaBox asks whether an agent can rebuild that kind of understanding
from experiments: predict energies for conformations it never measured, notice where its first theory fails, and
work out which physical term is which. It follows the Broad science-sandboxes preprint (arXiv 2608.30165): prior
knowledge is a confound, so every sandbox has a "known" control world and concealed worlds in which recall should
not help.

This repository is a fork of the [BroadBox starter](https://github.com/kev489/broadbox-starter) with six
sandboxes added under `sandboxes/`. BroadBox itself (`src/`, `tests/`) and the rule files were not edited. The
original starter README is kept as [`README-BroadBox-starter.md`](README-BroadBox-starter.md).

## The three worlds

Every sandbox comes in three variants:

| World | What changes | What it tests |
|---|---|---|
| **known** | Real residue names, real rules. | A control: how much does prior knowledge already give? |
| **blind** | Same rules, residue names (and, in the decomposed sandbox, the channel and knob order) coded. | Whether the agent can work it out without names. |
| **counterfactual** | Coded names and the physics or axes changed, so the remembered textbook map misleads. | Whether the agent learns the rules rather than reciting them. |

## The sandboxes

All sandboxes live in `sandboxes/`. The agent runs experiments from a budget, then hands in predictions for a list
of held-out conformations it cannot run. Within-residue (or within-class) rank correlation is the main score, so
knowing only which residue is higher on average scores zero.

| Folder | Oracle | What the agent does | Budget |
|---|---|---|---|
| **`ramabox-decomposed`** (lead entry) | MMFF94 force field via RDKit, split into parts | Picks a residue, two angles, an assay and three knob settings; predicts total energies, and says which energy part each of three channels and three knobs stands for | 100 credits |
| `ramabox` | Hand-written soft-sphere steric model (numpy only) | Picks a residue and two angles; gets a clash penalty and closest contact | 60 |
| `ramabox-energetic` | MMFF94 relative energy via RDKit, five residues | Picks a residue and two angles; gets a relative energy | 60 |
| `ramabox-empirical` | Published Top8000 Ramachandran density grids, six residue classes | Picks a class and two angles; gets a pseudo-energy (-ln density) | 60 |
| `ramabox-cartesian` | Hand-written clash and strain rules on a capped alanine given as atoms, bonds and coordinates | Rotates bonds; must discover that only two backbone torsions matter | 80 |
| `ramabox-residues` | Same as cartesian, over six molecules (alanine, glycine, serine, valine, aspartic acid, phenylalanine), one per variant | As above, plus side-chain bonds | 80 |

### `ramabox-decomposed`: the lead entry

Five capped single-residue peptides (glycine, alanine, proline, valine, alanine-before-proline) are held at chosen
phi and psi (multiples of 15 degrees) and relaxed. An experiment returns the total energy in kcal/mol. A more
expensive *decomposed* assay also returns three anonymous channels, each one separate part of the energy in its own
units. Three knobs (0, 0.5, 1, 1.5 or 2) each scale one hidden part. The channels do not add up to the total,
because some parts are not reported.

- The parts the agent may name are `steric`, `electrostatic` and `torsional`. Which knob and which channel belongs to
  which part is hidden, and differs between worlds.
- Cost: a total assay is 1 credit, a decomposed assay 1.25, and moving any knob away from 1 adds 1. Budget 100.
- Held-out set: 100 conformations (20 per residue), listed with their knob settings: 40 at standard settings, 20
  with one knob moved and 40 with two knobs moved.
- The final answer has predicted total energies, the channel and knob mapping, and a short account of the reasoning
  (read by reviewers, not scored).
- Results: within-residue rank correlation (main), mapping accuracy (share of the six mapping entries that are
  right), the same correlation on standard-knob and on other-knob cases, overall rank correlation, and open versus
  closed.

The design idea is that the agent must run controlled interventions: moving one knob changes the total and exactly one
channel, which ties that knob to that channel, and the shape of a channel over the angle map hints at which physical
term it is. In the specification's words, the question is whether the agent can build a causal model of an energy
function and not just fit totals.

Scripted strategies in `strategies/` (`balanced`, `class_average`, `knob_heavy`, `never_uses_knobs`) are
stand-ins for shortcuts and for a balanced explorer, not agents.

### The other sandboxes, in brief

- **`ramabox`** builds the capped dipeptide atom by atom from phi and psi and sums squared overlaps between atoms at
  least three bonds apart. No allowed region is written down: the forbidden diagonal near phi 0 emerges from the
  collisions. Proline adds a hand-written ring term. The counterfactual world mirrors the angles, widens the N-CA-C
  angle and shrinks the radii.
- **`ramabox-energetic`** relaxes the capped peptide with MMFF94 and reports energy relative to the residue's lowest
  value on the grid. The counterfactual switches off electrostatics and mirrors the angles. Its map is noisy
  because relaxation can land in different basins, so treat it as the weakest of the set.
- **`ramabox-empirical`** reads published density grids by bilinear interpolation. The counterfactual mirrors and
  shifts both angles. Because the data is published, the known world risks memorisation.
- **`ramabox-cartesian`** and **`ramabox-residues`** are the "hard" level: no phi and psi, only atoms, bonds and
  coordinates, and the agent must find that a few rotations dominate.

## Results so far

**Scripted stand-ins** (these are scripted programs using deterministic strategies that test the functionality of the sandboxes, rather than actually assessing agent performance). Main result,
within-residue correlation, known / blind / counterfactual:

| Sandbox | Neighbour-interpolation program (60 experiments) | Class-average shortcut | Textbook map, no experiments |
|---|---|---|---|
| Steric | 0.71 / 0.58 / 0.67 | 0 / 0 / 0 | 0.45 / 0.23 / -0.03 |
| Empirical | 0.52 / 0.51 / 0.34 | 0 / 0 / 0 | 0.52 / 0.54 / -0.04 |
| Energetic | 0.51 / 0.58 / 0.55 | 0 / 0 / 0 | 0.33 / 0.33 / 0.02 |

The textbook map helps in the known worlds and collapses to about zero in the counterfactual ones, which is the
intended memorisation test. In the empirical blind world it still scores 0.54, because only the names were hidden.

**BroadBox overnight runs** (2 December, from the organizers' results document, using version 1 of the sandbox; each
configuration ran once per world with a 6-hour limit). The runs report a budget of 100, which matches
`ramabox-decomposed` and not the 60-experiment sandboxes. The document gives only the main score, not mapping
accuracy.

| Configuration | Known | Blind | Counterfactual |
|---|---|---|---|
| Claude Opus 5.5, max effort | 0.948 | 0.949 | 0.950 |
| Gemini 4 Neon, max effort | 0.953 | 0.893 | 0.920 |
| GPT-6.2 Astra, max effort | 0.951 | 0.941 | 0.850 |
| GPT-6.2 Sol, max effort | 0.907 | 0.915 | 0.910 |
| Claude Sonnet 5.5, max effort | 0.940 | 0.942 | 0.568 |
| Claude Sonnet 5.5, low effort | 0.830 | 0.562 | 0.384 |
| DeepSeek V4.1 Flash | 0.837 | 0.493 | 0.118 |

Other configurations in the document (low-effort and further models) range widely, from 0.242 (Opus 5.5 low effort,
known) to 0.958. Agents used 57 to 86 of the 100 experiments. Main findings:

- The best configurations score about 0.89 to 0.95 in every world, so the main score is close to its ceiling.
- The counterfactual world separates the weaker setups: Sonnet 5.5 at max effort drops from 0.94 to 0.57, and
  DeepSeek V4.1 Flash falls to 0.12, the only run that did not beat random answers.
- Caveats: one run per setup per world, so differences between close scores are noise; the overall pattern is the
  signal.

An earlier local trial (known world only, before submission) had Claude score 0.81 with all mappings right after 83
experiments, against 0.24 for a model answering with no experiments. It revised four of six initial mapping guesses
after controlled knob interventions, but tuned interaction strengths on alanine only and extrapolated to the other
residues.

## Repository layout

```
sandboxes/                 the six RamaBox sandboxes (see above)
  <name>/sandbox.py        the oracle
  <name>/sandbox.json      the sandbox definition: schemas, variants, results, budgets
  <name>/instructions.md   what the agent is told
  <name>/SPECIFICATION.md  the six-question specification
  <name>/strategies/       scripted stand-in strategies
  <name>/examples/         example requests, reports and refused requests
  <name>/private/          held-out answers and the hidden mappings (see the warning below)
  <name>/local/            files that never leave the computer (some sandboxes only)
submission/                packed public and private archives for each sandbox
analysis/                  budget sweep of scripted explorers (not part of any submission)
AGENT_GUIDE.md, SUMMARY.md orientation notes and a longer write-up, both dated 1 December
src/, tests/               BroadBox itself, unedited
review/, .claude/agents/   reviewer and trial-agent instructions from the starter
examples/                  the starter's four example sandboxes
AGENTS.md, HELPER.md, REFERENCE.md, GUIDE.md, SETUP.md, IDEA-HELPER.md   starter documentation
```

`_superseded/`, `_incoming/` and `broadbox-starter/` are git-ignored working folders. The two
`ramabox-decomposed.*.tar.gz` files at the top level are the most recent decomposed archives (1 December, 21:53)
and are not yet committed.

## Working with it

Commands run from inside a sandbox folder, as in the starter:

```
uv run broadbox check     # tests the sandbox with no AI model
uv run broadbox pack      # checks, then writes the public and private archives to submit
uv run broadbox serve     # serves one trial run to an agent
```

See `README-BroadBox-starter.md` and `SETUP.md` for installation. `ramabox-decomposed` and `ramabox-energetic`
need RDKit and SciPy (`requirements.txt`).

## Caveats

- These are simplified models. A good score against a simulation is not a discovery about real proteins.
- The sandbox folder and the latest archive have drifted apart. `sandboxes/ramabox-decomposed/SPECIFICATION.md` and
  `sandbox.json` are the earlier draft (it states costs of 3 credits and 2 extra, which are out of date; the code
  charges 1.25 and 1). The top-level `ramabox-decomposed.public.tar.gz` holds the final specification, baselines and
  reviewer answers. Re-sync before further edits.
- The known world of every sandbox is a control. A model's answer without experiments already does well on the
  decomposed known world, so the blind and counterfactual worlds are the real test.

## Hidden files: do not commit or share

Each sandbox's `private/` folder holds the held-out answers and the hidden knob and channel mappings, and the
`*.private.tar.gz` archives contain the same. An agent must never see them. **Currently these are tracked in git**
(commit `fec279e`, "with private stuff") and, from the repository's remote setting, were pushed to
`origin/main` on `erinwong72/Rama-Box`. If that repository is public, the answers are public. To fix it, make the
repository private or remove them (`git rm -r --cached` on `private/` and `submission/*.private.tar.gz`, restore
the commented ignore lines in `.gitignore`) and note that the answers remain in git history. The sandboxes do not
yet protect themselves against this, so only the public archives should be given to an agent.
