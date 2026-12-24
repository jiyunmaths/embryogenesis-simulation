# Cavity-interface memory: protocol (cavity-interface-memory-v1)

Claude, 10 December 2026. Requested by the user ("Cavity-interface memory"; priority 3 of the causal-loop plan).

## Question

single-cell-challenge-v1 showed that a fate belongs to the cell and passes to both daughters, but all 20 targets
were outer cells. Do cells that line the cavity, and inner cells, resist, recover or hold a challenged fate in
the same way? And is what persists carried inside the cell or supported by its surroundings?

## Model

Frozen reference with: one clock, pump-capacity limit (4.813 µm³/s, measured permeability), pump on at t = 9.125,
seventh division round (128 cells). Couplings on: moving cells, pocket-body cavity, shell envelope, ligand
compartment. Step 0.125. GPU: GTX 1080 Ti, 4 workers.

New off-by-default option `signal_replay` (full reference tests rerun with it off): on named steps a named cell
reads a given ligand level instead of its surroundings; its own commitment memory still adds.

## Design

Five histories (1311–1315). Controls run first. At the pulse start (t = 18.625, 80 cells) every cell of the
control is classed:

- **lining:** touches the cavity and is not flagged inner;
- **inner:** flagged inner by the model;
- **outer:** neither.

Rule for targets, fixed before any run: in each class present, the first cell by address of each fate that is
decided, not yet divided, and divides at least 0.5 units after the pulse ends. A GATA6-high target has its signal
blocked, a NANOG-high target has it boosted (gain 1, offset 3), from t = 18.625 to 22.625. The signal is then
restored, the cell divides, and its descendants are followed to t = 30.

- **Replay arm (lining targets only):** the same run again, except that after the pulse the target's lineage reads
  the ligand level the same cells read in the control. If an outcome needs the cell's own altered surroundings,
  native and replay runs will differ.
- **Sham:** one run that replays the control input to an unchallenged lining lineage. It should reproduce the
  control.

At most 46 runs (5 controls, up to 30 native, up to 10 replay, 1 sham).

## Commitment is defined by what the cell does

Each challenged run gets one category, from labels only:

- **resisted:** label at the pulse end equals the control's;
- **held:** changed, and every descendant at t = 30 keeps the new label;
- **recovered:** changed, and the descendants' labels equal the control's;
- **split:** changed, anything else.

The model's memory variable is reported beside the category and enters only forecast M7.

## Known before registration

Read from finished runs of single-cell-challenge-v1: with an early cavity the model has only 1–4 inner cells of
80 at the pulse start, so the inner class may be empty in some histories (M3). The coarse build check (history
1316, step 0.5) printed no outcome. From the earlier study: every boosted cell converted and held; blocked cells
changed only at memory 0.51–0.55 and mostly recovered. The memory is one-sided (GATA6), so recovery after a block
is built into the rules; what is open is whether class changes anything.

## Forecasts

| | Forecast | p |
|---|---|---|
| M1 | All controls and planned runs complete and clean | 0.65 |
| M2 | Every history has a lining target of each fate | 0.80 |
| M3 | At least three histories have an inner target | 0.40 |
| M4 | Every boosted target changes by the pulse end, in every class | 0.85 |
| M5 | At least 90% of changed boosted targets are held | 0.80 |
| M6 | No changed blocked target is held | 0.70 |
| M7 | Blocked targets: all with memory ≥ 0.8 resist and all with memory < 0.6 change | 0.60 |
| M8 | Every replay run has the same category as its native pair | 0.80 |
| M9 | The sham lineage equals the control at the pulse end and at t = 30 | 0.75 |
| M10 | No other cell changes label in at least 90% of challenged runs | 0.80 |

Scoring: Brier over those that can be scored. Independent verifier
`reviews/2026-12-10-claude-cavity-interface-memory-verify.py`.

## Limits known in advance

One target per fate per class per history, so class comparisons rest on at most five cells each. One pulse length
and strength each way. The replay holds the reading constant over each step at the control's end-of-step value.
Follow-up ends at t = 30, 4.9 units after the last division, shorter than the earlier study's 34.5. Class is
taken at the pulse start; a cell may leave the cavity wall later.
