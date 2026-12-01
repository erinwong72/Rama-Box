# AGENT_GUIDE.md: orientation for an AI coding agent working on RamaBox

Read this first. It is written for an AI coding agent that has been pointed at this repository by the person
who inherited it (the "scientist"). Your job is probably one of: (a) summarize the repo for the scientist,
(b) help them run a trial agent on the chosen sandbox, (c) help them finish the write-up. This file says where
everything is. It contains no hidden answers: those live in `private/` folders (see "Hidden files").

Written 2026-12-01 (BroadBox hackathon day, submission deadline 6 PM ET). Facts below are from that day.

## 1. What this project is

RamaBox asks: can an AI agent rediscover the rules of protein backbone geometry (the Ramachandran map: which pairs
of backbone torsion angles phi and psi are possible) by running experiments, instead of recalling them? It follows
the Broad science-sandboxes preprint (arXiv 2608.30165): prior knowledge is a confound, so each sandbox has a
"known" control (real names) and concealed worlds ("blind": coded names; "counterfactual": coded names and changed
physics) where recall should not help.

This repository is the BroadBox starter (`kev489/broadbox-starter`) with six sandboxes added under `sandboxes/`.
BroadBox itself (`src/`, `tests/`) and the rule files (`AGENTS.md`, `REFERENCE.md`, `HELPER.md`, `SETUP.md`,
`GUIDE.md`) are the organizers' and were not edited. A sandbox is submitted to the hackathon as two archives: a
public one (specification and code the agent can see) and a private one (answers, never shown to the agent).

**No live AI agent has been run on any of these sandboxes yet.** Every score in this file is from a scripted
stand-in program in `strategies/`, not from an agent. Do not describe them as agent results.

## 2. The six sandboxes, and which one is the chosen direction

| Folder | What it is | Status |
|---|---|---|
| `sandboxes/ramabox` | Steric oracle: capped dipeptide built from phi, psi; soft-sphere clash penalty (numpy only). 3 residues (glycine, alanine, proline). | Checked, packed. The original submission. |
| `sandboxes/ramabox-empirical` | Pseudo-energy from published Top8000 Ramachandran density grids, 6 residue classes. | Checked, packed. |
| `sandboxes/ramabox-energetic` | MMFF94 energy via RDKit, 5 residues, two torsions held. | Checked, packed. Weakest of the three; relaxation may land in different basins. |
| `sandboxes/ramabox-cartesian` | "Hard" version: the agent gets atoms, bonds and Cartesian coordinates of one molecule (capped alanine), rotates bonds by index, and is never told the molecule has two key torsions. | Checked, packed. |
| `sandboxes/ramabox-residues` | The Hard version over six molecules (alanine, glycine, serine, valine, aspartic acid, phenylalanine), one per variant. | Checked, packed. Proline and 13 other residues not done. |
| **`sandboxes/ramabox-decomposed`** | **The chosen direction.** Residues plus torsion angles, with the MMFF energy split into steric, electrostatic and torsion parts, shown as anonymous channels and scaled by secret knobs. | Checked (0 hard failures, 2 optional flags), packed. Not yet run with a live agent. |

The scientist said they are "pretty sure" they want to go with `ramabox-decomposed` (residues, knobs, energies
plus sterics). The older sandboxes are comparison material for the write-up.

## 3. Repository map

- `AGENTS.md`, `REFERENCE.md`, `HELPER.md`, `SETUP.md`, `GUIDE.md`, `README.md`: organizers' rules. `AGENTS.md`
  is the full procedure for a coding assistant (interview, build, check, review, pack). Read it before changing
  any sandbox.
- `src/broadbox/`: BroadBox (the `check`, `pack`, `serve`, `call` commands). Do not edit.
- `sandboxes/<name>/`:
  - `sandbox.py`: the oracle (`oracle`) and the scoring (`evaluate`).
  - `sandbox.json`: the request and report formats, held-out sets, final-answer fields, results, variants and budgets.
  - `public.py` / `public.json`: public rules (the experiment cost; the list of parts the answer may name). Only in `ramabox-decomposed`.
  - `instructions.md`: what the agent is told. `SPECIFICATION.md`: the six-question hackathon specification.
  - `strategies/`: scripted stand-ins ("reference" and "shortcut" programs) used by `check` for scoring.
  - `examples/`: sample requests, reports and refused requests, one folder per variant.
  - `private/`, `local/`: hidden. **Git ignores them** (see below).
  - `requirements.txt` (where present): extra Python packages (`rdkit`, `scipy`).
- `analysis/`: `budget_sweep.py` (how scores change with budget, scripted explorers) with `budget_sweep.json/png`
  and `error_maps.png`. Not part of any submission.
- `SUMMARY.md` and `HANDOFF` material may also sit in the scientist's Rama-Box folder or Google Doc; this file is
  the in-repo version.

### Hidden files (important)

`.gitignore` excludes `sandboxes/*/private/`, `sandboxes/*/local/`, `.broadbox/`, `runs/` and `*.tar.gz`. So a
clone or download of the repository **does not contain the hidden answers or the packed archives**. Without
`sandboxes/ramabox-decomposed/private/` the sandbox cannot be served or checked. The scientist's own Rama-Box
folder has them: `sandboxes/*/private/` and `submission/*.tar.gz`. To run anything, the scientist must give you
that full folder (or unpack `submission/ramabox-decomposed.private.tar.gz` and `.public.tar.gz` into
`sandboxes/ramabox-decomposed/`). Never copy private contents into a public file, a commit, a document or a message to
a trial agent.

## 4. The chosen sandbox: `ramabox-decomposed`

### 4.1 System
Five capped single-residue peptides (acetyl, residue, N-methyl amide): glycine, alanine, proline, valine, and
alanine-before-proline. Each is relaxed with the MMFF94 force field (RDKit) while the two backbone torsions phi
and psi are held at the requested values (multiples of 15 degrees from -180 to 165).

The relaxed energy is a sum of one **fixed part** (bond stretch, angle bend, stretch-bend, out-of-plane; cannot be
changed) and three **tunable parts**: van der Waals (steric), electrostatic (this carries charge and hydrogen-bond
effects) and torsion. The oracle is in `sandbox.py`: `parts()` relaxes the structure under the knob-scaled energy
(scipy L-BFGS-B over RDKit's separate term force fields) and returns the four energies; `energies()` makes them
relative to a fixed reference shape of the residue (phi -75, psi 150, standard knobs) and compresses totals above
20 kcal/mol (`20 + 20 ln(e/20)`) so strained shapes do not all tie at the cap.

### 4.2 Experiment request and report
Request fields (all required): `residue`, `phi`, `psi`, `assay` (`total` or `decomposed`), `knob_1`, `knob_2`,
`knob_3` (each 0, 0.5, 1, 1.5 or 2; 1 is standard). Report: `total_energy` (kcal/mol, can be negative); a
`decomposed` assay also returns `channel_a`, `channel_b`, `channel_c`.

- Each **knob** scales one tunable part. Which knob scales which part is secret and differs per variant.
- Each **channel** is one tunable part, rescaled by a secret per-channel factor, in a secret order that differs per
  variant. The channels do not sum to the total (the fixed part is not shown).
- **Cost** (`public.py`): total assay 1 credit, decomposed assay 1.25, plus 1 if any knob is not 1. Budget 100 credits.
- A request that names a held-out case (same residue, phi, psi and knobs) is refused at no charge.

### 4.3 Variants (worlds)
`known` (real residue names), `blind` (residues coded F1 to F5), `counterfactual` (residues coded G1 to G5, angles
mirrored, dielectric constant changed, so the electrostatic part behaves differently). Knob and channel orders
differ between variants, so a mapping learned in one world does not transfer.

### 4.4 Held-out set and the final answer
One listed held-out set per variant, `held_out_conformations`: 100 cases (20 per residue), each listed with its
own knob settings: 40 at standard knobs, 20 with one knob moved (to 0 or 2) and 40 with two knobs moved. The angle
pairs are drawn from the low-energy part of each residue's map (standard-knob energy at most 20 kcal/mol), where
knob effects are comparable to the spread between angles. The final answer has: `predictions` (total energy for
each of the 100, at the knob settings listed with it), `channel_a/b/c` and `knob_1/2/3` (each one choice from the
public list `components`: steric, electrostatic, torsional), and a free-text `account` (reviewed, not scored).
The agent's instructions say knobs exist, what they cost, and that test cases include other knob settings. They do
not say what the knobs control and do not tell the agent to balance.

### 4.5 Scoring (`evaluate` in `sandbox.py`)
- `within_residue_correlation` (main): Spearman rank correlation inside each residue, averaged, over all 100 cases
  at their listed knob settings. Predicting each residue's average scores 0, and ignoring the knobs loses most of
  the other-knob cases.
- `mapping_accuracy`: share of the six mapping choices that are right (chance about 1/3; 729 possible answers).
- `standard_knob_correlation` and `other_knob_correlation`: the same correlation over the standard-knob cases only
  and the other-knob cases only.
- `rank_correlation` and `open_vs_closed`: supporting.

### 4.6 Scripted strategies (`strategies/`)
- `balanced.py` (reference): calibrates the knobs at two angle points of one residue (moving each knob and watching
  which channel scales, and how many kcal/mol a channel unit is worth), names channels by a crude shape rule (lowest
  minimum = electrostatic, smaller range = steric), spends the rest on decomposed assays at standard knobs over every
  residue, and predicts each case as its neighbours' total plus (knob - 1) times the neighbours' part values.
- `never_uses_knobs.py` (shortcut): only standard-knob total assays, predictions ignore knob settings, mapping
  guessed in list order.
- `knob_heavy.py` (shortcut): all credits on total assays at random knob settings, so angles are sampled thinly.
- `class_average.py` (shortcut): each residue's average energy; scores 0 on the main result by construction.

### 4.7 Results so far (scripted)
Main result (`within_residue_correlation`), average of 8 seeds in my own simulation harness of the strategies (not
read from `check`, which runs one seed): balanced 0.24 / 0.30 / 0.66, never-uses-knobs 0.19 / 0.18 / 0.40 for known /
blind / counterfactual. The mapping score for balanced was 0.33 / 1.0 / 0.83 versus 0.0 / 0.5 / 0.17 for never-uses-knobs
(its fixed list-order guess). Knob-heavy was lower than both on the main result. So balanced wins in all three worlds,
but on `known` the margin is small and absolute scores are low. `check`'s own single-seed run gave the reference only
0.13 on known (flag D5 notes knob_heavy gets 0.15 of what experimenting adds there).

### 4.8 Known limits (state these in any write-up)
1. The margin between the balanced reference and the never-uses-knobs shortcut is small on `known` and results vary by seed, so a live agent's score needs several runs to mean anything. `check` flags this as optional advisory D5.
2. The mapping result has only 729 possible answers; `check` flag C10 asks whether BroadBox should hold scores
   back. The scientist has not answered it.
3. The oracle is a force field, not experiment. It is "invented, modelled on a real field". Hydrogen bonding
   appears only through MMFF's electrostatic term.
4. Held-out angles come from the low-energy region of each residue, so the test is about the allowed part of the map. A few cases with an electrostatic knob at 2 hit the -150 kcal/mol floor. The channels omit the fixed part, and totals above 20 kcal/mol are compressed, so channels do not sum to the
   total. Strained clash energy often shows up in the fixed part rather than the steric channel.
5. The knobs scale energy terms (not atom radii), and the structure is relaxed under the scaled energy.
6. Relaxation starts from one fixed embedded geometry per residue, so some pockets may reflect basin choice.
7. Proline's ring is handled by MMFF, not by a hand-written rule; the scripted channel-naming rule is only a heuristic.
8. The specification lines are drafts the scientist has not confirmed. The second-AI review and the
   no-experiments (model-without-tools) steps from `AGENTS.md` were not run.

## 5. Other sandboxes in brief (comparison material)
Main results are within-residue (or within-class) rank correlation, known / blind / counterfactual.
- `ramabox` (steric): neighbour program 0.71 / 0.58 / 0.67; class average 0; textbook-map shortcut 0.45 / 0.23 / -0.03.
- `ramabox-empirical`: 0.52 / 0.51 / 0.34; class average 0; textbook map 0.52 / 0.54 / -0.04.
- `ramabox-energetic`: 0.51 / 0.58 / 0.55; class average 0; textbook map 0.33 / 0.33 / 0.02.
- `ramabox-cartesian`: scripted reference 0.90 / 0.72 / 0.95; coordinate-fitting shortcut 0.67 / 0.67 / 0.78.
  (The shortcut is not near zero; held-out angles sit between the 15-degree steps.)
- `ramabox-residues` (known = alanine, then glycine, serine, valine, aspartic acid, phenylalanine): reference vs
  coordinate-fit shortcut 0.84 vs 0.66 (alanine), 0.70 vs 0.48 (serine), 0.54 vs 0.42 (valine), 0.27 vs 0.43
  (aspartic acid), 0.46 vs 0.31 (phenylalanine). The reference weakens as side chains grow.
Budget-sweep results (how score changes with 20 to 100 experiments, and which angle regions are least explainable)
are in `analysis/`.

## 6. Commands (run from the repository root unless noted)

Install once: `uv sync` (needs `uv`; see `SETUP.md`). Sandboxes that need packages use
`--with-requirements requirements.txt`.

```
cd sandboxes/ramabox-decomposed
uv run --project ../.. --with-requirements requirements.txt broadbox check   # about 5 minutes (runs the strategies)
uv run --project ../.. --with-requirements requirements.txt broadbox pack    # writes the two archives
```
`check` writes `.broadbox/check-report.txt` and `.json` and the exact text the agent will read in
`.broadbox/agent-view/<variant>/opening-message.txt` and `describe.txt`. Read those before running an agent.

### Running a live agent (a "trial")
Rules from `AGENTS.md` ("Trying an agent"): the coding assistant never plays the agent itself, because it has seen
the hidden data. The trial agent runs on the scientist's account and computer, and can read every file on it, so
its result is a rough look and never an official score.

1. In a terminal: `cd sandboxes/ramabox-decomposed` then
   `uv run --project ../.. --with-requirements requirements.txt broadbox serve --variant known`
   (also run `blind` and `counterfactual`; one run per variant). Keep it running; it prints the scientist's steps,
   the address and credential, and ready-to-paste settings for Claude Code, Codex CLI and OpenCode.
2. In a new terminal, start the agent program with those settings and give it the opening message file that `serve`
   names. The agent needs its own API access or login (for Claude Code, a signed-in Anthropic account or
   `ANTHROPIC_API_KEY`); BroadBox credits for Claude or Devin come from the organizers.
3. The agent works in `~/broadbox-trials/<run id>/` (`lab/`, and `submission/` if it writes files). The run ends
   when it locks its answer, after 180 minutes, or when stopped; `serve` then evaluates and prints a summary.
4. The run's records are in the sandbox's `runs/` folder (left out of archives). With `--for-helper`, the address
   and credential go to `~/broadbox-trials/serving.json` instead. `uv run broadbox call <tool> '<json>'` calls one
   tool of a served run (for smoke tests; do not do it as the agent).

### Analysing the trajectory
After a run, read: the experiment log and notebook under `~/broadbox-trials/<run id>/lab/` (each experiment's
request, report and the agent's rationale, plus its notebook) and the records under `sandboxes/ramabox-decomposed/runs/`.
Questions worth answering for the write-up:
- Did it use the decomposed assay and the knobs, and how many credits did it spend on each?
- Did it tie knobs to channels by scaling (the clean way) or guess?
- Which regions of the (phi, psi) map did it sample, per residue, and where were its held-out errors largest?
- Did a blind or counterfactual world change its behaviour compared with `known`?
- Compare its three scores with the scripted programs above. Review hypotheses, discriminating experiments and
  revisions with `review/notebook-rubric.toml` (the review tooling is not built).
Do the scoring by calling `evaluate` from `sandbox.py` on its locked answer, not by eye.

## 7. What is left (for the write-up and the submission)
1. Run a live agent on at least `known` and one concealed variant; report its scores beside the scripted ones.
2. Run the scripted strategies for several seeds in `check`-independent form to firm up the known-world margin.
3. Answer the optional `check` flags C10 (small answer space) and D5 (shortcut strength), and record notes in
   `check_notes` of `sandbox.json` only once the scientist confirms them.
4. The scientist must confirm or correct the draft specification lines in `SPECIFICATION.md`, and run the
   second-AI review and the no-experiments steps (`AGENTS.md`, rules 12 and 13).
5. Submit through the form linked in `SETUP.md`: the two archives per entry (`submission/` in the scientist's
   folder), the fingerprint lines `pack` prints, the team's Google Doc shared as editor with the two organizers.
   Decide which entry leads (`ramabox`, `ramabox-cartesian`, `ramabox-residues` or `ramabox-decomposed`).
6. The scientist's own repository (`erinwong72/Rama-Box`) had no commits at last report; they need to commit and push.
7. Optional extensions: proline and the other residues in `ramabox-residues`; a UFF comparison force field for
   the decomposed sandbox; a decomposed variant with a changed hydrogen-bond strength.

## 8. Conventions when you edit
- Edit only inside one `sandboxes/<name>/` folder; never `src/`, `tests/` or the rule files.
- After any change, rerun `check`, then `pack`. Do not delete files with `rm -rf`; create new folders instead.
- Keep hidden values out of public files. `check` test E3 fails when a held-out value shows up in anything the
  agent can read. Do not paste `private/` content into this file.
- Never attribute scores to an agent unless a live agent produced them.
