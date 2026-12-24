# Coupled-objectives scorecard: identity, signalling and shape from the same runs, with each link removed in turn

Claude session, 7 December 2026. Drafted, built, registered and run in one go (user: "Yes, build it", after the plan for evaluating the three objectives together). Study `coupled-objectives-scorecard-v1`. Registration time and file hashes are in `registration.json` in the output folder `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/coupled-objectives-scorecard-v1/`.

This is steps 1 and 2 of that plan. It follows the user's instruction of 7 December that the objectives be tested with their influence on each other switched on.

## Questions

1. With every coupling on, what does one set of runs score on identity, signalling and shape at once, including two criteria that need more than one objective (order of events; which cells line the cavity)?
2. How much does each objective change when one link between them is removed?

## Design

Live model in lens mode with pocket bodies, shell envelope, wall tension 0.34 mN/m, cavity ligand compartment with no decay, 50 nm gap, 3% seed spread, step 0.125, zygote (first-cleavage cue 10⁻⁴) to t = 42. Ten histories: 1311–1315 and 1317–1321. Five arms, 50 runs.

| Arm | Change | Link removed |
|---|---|---|
| `full` | none (model default) | – |
| `no_cavity` | pump off | cavity → signalling and identity |
| `no_fate_feedback` | `identity_feedback=False`: the identity contrast is zero in pocket wall tension, cell–cell tension and traction | identity → shape |
| `isolated` | `ligand_exchange=0`, `cavity_exchange=0`: no ligand passes between cells or through the cavity | signalling between cells |
| `mixed` | `ligand_exchange=100`: ligand is close to well mixed | shape → signalling (position no longer matters) |

Cell reading of the cavity (`cavity_sensing`) is off in every arm. The sensing study was still running when this was drafted; its outcome was not known.

Two links cannot be removed with a switch and are not tested: the effect of cleavage geometry on anything (cells must divide and pack), and the network's own ligand → fate response (removing it removes identity itself).

### Scorecard (each run, at t = 42)

- **Identity:** numbers of NANOG-high, GATA6-high and undecided cells. *Settling time*: the earliest time from which at least 90% of the 64 final cells, traced through their ancestors, always carry their final class. *Mixed clones*: how many of the eight third-generation clones hold both NANOG-high and GATA6-high cells.
- **Signalling:** mean own-site ligand; mean of NANOG-high cells minus mean of GATA6-high cells.
- **Shape:** time and contact of the first opening; pocket water; whether one body holds at least 80% of it (*one cavity*); whether that cavity is to one side (at most 8 µm of tissue on its near side and at least 20 µm on its far side, the rule of the shell-law study).
- **Joint:** whether fates settle before the first opening; *lining excess*, the GATA6-high fraction of the cells facing the cavity minus that of the rest (0 with no cavity).

### Link effects (each removal arm against `full`, same history)

Cells whose class differs; median over cells of the relative change in own-site ligand; ratio of pocket water; whether the first opening is at the same contact.

## What was seen before registration

- Histories 1311–1315 in the default model to t = 48 (enrichment study): one cavity of 254–277 pL, to one side in 4 of 5, and no cell differing from the no-cavity run. I did not look at when fates settle, at clones, or at lining in the default arm.
- Histories 1317–1321 to t = 30 under the older capacity rule (shell-law study): one cavity to one side in all five. Their fates have not been examined by me at any time.
- November entry-cue work: with a cue of 10⁻⁴ at first cleavage the fate map was fully clonal (16:16 at 32 cells).
- Site studies of 6 December: the first opening is chosen by sub-percent margins among the contacts with the lowest opening pressure, and identity lowers that pressure at GATA6–GATA6 contacts (22% tension modulation).
- November shared-pool work: with a common ligand pool and no noise, no NANOG/GATA6 pattern formed.
- No run of `no_fate_feedback`, `isolated` or `mixed` in the live model before registration except a plumbing check (history 1316, step 0.5) that reports only whether runs finished and whether every forecast could be scored.

## Gates

A run is complete if it finishes at t = 42 (including the model's ligand and water conservation checks) with a clean solver, the independent water ledger closed to 10⁻⁵, envelope error below 10⁻⁹ and no body on the surface; `no_cavity` holds no water. Whether a single cavity forms is an outcome, not a gate. A forecast is scored only if every run it uses is complete.

## Forecasts

| | Statement | p |
|---|---|---|
| C1 | All 50 runs are complete | 0.60 |
| C2 | `full`: at least 8 NANOG-high and 8 GATA6-high cells in all 10 histories | 0.85 |
| C3 | `full`: one cavity to one side in at least 8 of 10 | 0.75 |
| C4 | `full`: fates settle before the first opening in at least 8 of 10 | 0.80 |
| C5 | `full`: no mixed clone in at least 8 of 10 (fates are clonal) | 0.70 |
| C6 | `full`: lining excess is positive in at least 7 of 10 | 0.70 |
| C15 | `full`: NANOG-high cells sit at higher own-site ligand than GATA6-high cells in all 10 | 0.70 |
| C7 | `no_cavity`: no cell differs from `full` in any history | 0.85 |
| C8 | `no_fate_feedback`: first opening at a different contact in at least 7 of 10 | 0.70 |
| C9 | `no_fate_feedback`: at most 2 cells differ in every history | 0.70 |
| C10 | `no_fate_feedback`: mean lining excess is lower than in `full` | 0.70 |
| C14 | `no_fate_feedback`: pocket water within 10% of `full` in every history | 0.70 |
| C11 | `isolated`: at least 8 cells differ in at least 8 of 10 | 0.70 |
| C12 | `mixed`: at least 8 cells differ in at least 8 of 10 | 0.70 |
| C13 | `isolated` and `mixed`: pocket water within 10% of `full` in every history | 0.60 |

Reasons:

- **C2–C5, C15:** the cue sets a clonal map early, before the pump starts at t = 18, and NANOG-high cells are the secretors. C4 and C5 passing would be *failures against embryos*, where fates are still plastic when the cavity opens and the two fates are intermingled; I forecast what the model does, not what is correct.
- **C6, C8, C10:** identity lowers the opening pressure at GATA6–GATA6 contacts, so the cavity should start between GATA6-high cells and be lined by them for that reason alone; without the feedback the site should move and the excess fall. If so, the lining result is built in by a sign choice rather than produced by signalling.
- **C7:** the cavity without ligand decay was fate-neutral in five histories.
- **C9, C14:** earlier tension tests moved tissue shape by fractions of a percent; cavity size is rate-limited by the pump and envelope.
- **C11:** an isolated secreting cell keeps its own ligand, which I expect to push NANOG-high cells past the upper edge of the bistable window and leave GATA6-high cells with almost none.
- **C12:** with one shared ligand level there is nothing to tell cells apart except their history from the cue.
- **C13:** fates touch water only through the 22% tension term, which mattered little for size before; but a changed fate map can change the site, and sites sometimes fail to give one cavity.
- **C1:** two untested arms, five histories never run past t = 30, and 1311 has been an exception before.

## Analysis fixed in advance

Scoring is `score()` in `benchmarks/coupled_objectives_scorecard.py`. An independent verifier, `reviews/2026-12-07-claude-coupled-scorecard-verify.py`, written and pinned before registration and checked against the scorer on made-up tables, recomputes every outcome and prints each run's scorecard and the link-removal matrix (median over histories of each effect). The matrix is descriptive.

## Limits known in advance

- One step (0.125); inner/outer status is known not to be converged at this step and is not used.
- Envelope constants and the filling rate are unverified, so cavity size and timing are not compared with embryos here.
- The model has no outer-layer versus inner-mass fate, so "which cells line the cavity" is asked of NANOG/GATA6 only.
- `mixed` uses a factor of 100, not an exactly uniform pool.
- Removing a link by a switch also removes its indirect consequences; effects are totals, not direct effects.

## Build record

Filled in below at registration.

- 7 December, about 13:20 EST: two neutral switches added to `embryo/live_cavity.py` (`identity_feedback`, `ligand_exchange`). Reference tests of the live model and the cavity-ligand tests: 20 passed with the slow and full flags (archived run still reproduced exactly). Build check passed (`check`: history 1316 at step 0.5 to t = 42 in all five arms; all finished and every forecast could be scored; 624 s; no outcome printed). Scoring tests 4 passed; the verifier matched the scorer on two made-up tables.
- The sensing study's outcomes had not been read when this study was registered.
