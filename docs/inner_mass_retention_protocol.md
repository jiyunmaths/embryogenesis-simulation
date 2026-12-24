# Inner-mass retention: protocol (inner-mass-retention-v1)

Written 10 December 2026 (late evening) before any outcome. Runner `benchmarks/inner_mass_retention.py`,
verifier `reviews/2026-12-11-claude-inner-mass-retention-verify.py`, tests
`tests/test_inner_mass_retention_study.py`.

## Question

oriented-division-v1: radial divisions at the 8-to-16 and 16-to-32 rounds give 10–13 inner cells at
32 cells, and the cavity opening at 32 cells then removes all of them. inner-cells-v1: doubling the
cavity-face tension of outer cells kept 10–13 inner cells when the cavity opened late, but on the
early clock there were none to keep. Now that the divisions supply the cells: which tension
difference keeps an inner mass through cavity growth, and does the cavity then sit to one side?

## Design

Every arm has radial divisions (β = 1000, rounds 8-to-16 and 16-to-32, no polarity change) from the
runner subclass of oriented-division-v1, plus one of the model's existing options. Both act only
once a cavity body exists and are keyed on position (inner = no face on the embryo surface), not
on a cell state.

| arm | cavity-face tension of outer cells (`body_outer_face`) | inner–inner contact tension (`body_inner_cohesion`) | clock |
|---|---|---|---|
| radial | ×1 | ×1 | early |
| face15 | ×1.5 | ×1 | early |
| face2 | ×2 | ×1 | early and supply |
| cohesion | ×1 | ×0.5 | early |
| face2_cohesion | ×2 | ×0.5 | early |

30 runs. Frozen reference model, one-clock settings, histories 1311–1315, step 0.125, end 34.5,
64 cells, controls only. Couplings on: moving cells, cavity as a pocket body, shell envelope,
ligand compartment, fates. GPU energy gradient on the GTX 1080 Ti, 4 workers, low priority. No
model file is edited.

## Measures

As in oriented-division-v1: inner counts at t = 9.125, 12.125, 18.625, 28.125 and the end;
NANOG-high at the end; fates of inner cells (reported); cavity water, depth, side cosine;
one-sided mass = at least 8 inner cells, side cosine ≤ −0.5, depth ≥ 0.15. "In at least 4 of 5"
unless stated.

## Forecasts

| | statement | p |
|---|---|---|
| S1 | all 30 runs complete and clean | 0.30 |
| S2 | radial equals oriented-division-v1 radial-early cell for cell at the end, 5 of 5 | 0.85 |
| S3 | face2 (early): at least 8 inner cells at t = 18.625 | 0.55 |
| S4 | face2 (early): at least 8 inner cells at the end | 0.45 |
| S5 | face15: at least 8 inner cells at the end | 0.25 |
| S6 | cohesion: at least 8 inner cells at the end | 0.25 |
| S7 | face2_cohesion: at least 8 inner cells at the end | 0.50 |
| S8 | face2_cohesion ends with more inner cells than face2 (early) | 0.35 |
| S9 | face2 (supply): at least 12 inner cells at the end | 0.65 |
| S10 | no arm–clock pair gives a one-sided inner mass | 0.60 |
| S11 | face2 (early): NANOG-high at the end within 3 of radial | 0.70 |
| S12 | face2 (early): cavity water at the end at least 90% of radial's | 0.40 |

Reasoning. In inner-cells-v1 the doubled face tension kept 0–3 of about 4 inner cells on the early
clock and 10–13 on the late one, so it may keep most of 11 here; but the early cavity is half again
as large (695 against 448 pL) and I am unsure (S3, S4). Halved cohesion kept less and produced many
rejected steps (S6). If a mass is kept beside a large cavity the cavity must be off-centre, so a
one-sided mass is about as likely as retention itself (S10). The doubled tension made the cavity
8–16% smaller before (S12). Fates have not responded to position in any study (S11). Six of 35
radial runs were flagged for the cavity touching the surface last time (S1).

## Rules

One run of each job; failures kept; no rescue; post hoc analysis labelled. Not blind: I have seen
inner-cells-v1 and oriented-division-v1, and the radial arm repeats known runs.
