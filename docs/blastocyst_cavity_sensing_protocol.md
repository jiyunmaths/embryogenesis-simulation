# Cavity sensing: if the cells facing the cavity read its ligand directly, does the cavity shape fates?

Claude session, 7 December 2026. Drafted, built, registered and run in one go (user: "Yes, build it"). Study `blastocyst-cavity-sensing-v1`. Registration time and file hashes are in `registration.json` in the output folder `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-cavity-sensing-v1/`.

All arms run with shape feedback on (moving cells, cavity body, shell envelope), following the user's instruction of 7 December; the no-cavity arm is the control.

## Question

[`blastocyst-cavity-enrichment-endstate-v1`](blastocyst_cavity_enrichment_endstate_assessment.md) enriched the cavity's ligand to 1.26–1.40 times its neighbours with no effect on any cell, because a cell reads ligand only at its own site. Here cells can read the cavity directly. Does an enriched cavity then convert the cells that face it to the GATA6 lineage, as is reported for embryos (from memory, unverified)?

## What is new in the model

- `cavity_sensing` (σ): a cell reads a weighted mean of its own site and the cavity. The cavity's weight is σ × (area of the cell's surface on the cavity ÷ its whole surface), at most 1. σ = 0 is the earlier behaviour, σ = 1 is receptors spread evenly over the surface, σ = 5 is receptors gathered on the cavity face.
- `cavity_uptake`: by default a cell's receptor uptake follows its reading, so cells that read the cavity also remove ligand from it. Switched off, cells read the cavity but take nothing from it. That case is not physical for receptor-bound ligand; it is an upper bound on what an enriched cavity could do.
- Each step records the ligand level every cell reads.

## Design

Live model in lens mode with pocket bodies, shell envelope, wall tension 0.34 mN/m, cavity ligand compartment with no decay, 50 nm gap, 3% seed spread, step 0.125, zygote to t = 42, histories 1311–1315. 30 runs.

| Arm | Secretion into cavity (κ) | Reading of cavity (σ) | Cell–cavity exchange | Uptake from cavity |
|---|---|---|---|---|
| `none` | no cavity | | | |
| `plain` | 0 | 0 | 1 | – |
| `even` | 1 | 1 | 1 | yes |
| `face_only` | 0 | 5 | 1 | yes |
| `apical` | 5 | 5 | × 0.1 | yes |
| `apical_no_uptake` | 5 | 5 | × 0.1 | no |

Outcomes are read at t = 42. "Changed" is a different class from the `none` run of the same history. **Enrichment** is the cavity's concentration divided by the mean own-site concentration of the cells facing it.

## What was seen before registration

- The earlier study: with κ = 5 and exchange × 0.1 but no direct reading, enrichment is 1.22–1.39 at t = 42 and no cell changes.
- Earlier studies: the cells' own ligand level without a cavity is about 4.6; under the old sink rule GATA6-high cells began leaving their class when the level had roughly halved. I read these together with the one-cell bistable window (2.09–5.17, from the November memory battery) as placing the resting level near the upper edge, so a reading 15% or more above rest might convert NANOG-high cells. That inference is untested.
- Unit tests on eight cells: the ledger closes with reading and uptake from the cavity; the Jacobian matches finite differences; in one eight-cell case, cells reading an enriched cavity without uptake ended with less cavity ligand than with uptake, showing the network responds (fates and so secretion change).
- A plumbing check on history 1316 at step 0.5 reporting only whether runs finished.

## Gates

A run is complete if it finishes at t = 42 (including the model's ligand and water conservation checks) with a clean solver, the independent water ledger closed to 10⁻⁵, envelope error below 10⁻⁹ and no body on the surface; `none` holds no water; every other arm ends with one body holding at least 80% of the water and reports the cavity's ligand and the cells' readings at t = 42. Each forecast is scored only if every run it uses is complete.

## Forecasts

| | Statement | p |
|---|---|---|
| D1 | All 30 runs are complete | 0.75 |
| D2 | `plain` changes no cell in any history (repeats the earlier study) | 0.90 |
| D3 | `even` changes at most 2 cells in every history | 0.75 |
| D4 | `face_only` changes at most 2 cells in every history | 0.65 |
| D5 | `apical_no_uptake`: enrichment is at least 1.2 in every history | 0.65 |
| D6 | `apical_no_uptake` changes at least 3 cells in at least 4 of 5 histories | 0.55 |
| D7 | Every cell changed by `apical_no_uptake` faces the cavity and was NANOG-high without it (and at least one cell changes) | 0.50 |
| D8 | `apical`: enrichment is below `apical_no_uptake` in every history | 0.85 |
| D9 | `apical` changes at most 2 cells in every history | 0.50 |
| D10 | `apical_no_uptake`: GATA6-high cells are a larger fraction of the cells facing the cavity than of the rest, in at least 4 of 5 histories | 0.45 |

Reasons:

- **D3, D4:** without enrichment the cavity sits at its neighbours' mean, so reading it changes a cell's input by a few percent at most.
- **D5–D7, D10:** with no uptake the cavity should enrich as before. Cells reading mostly the cavity would then see 1.2–1.4 times the resting level, which may exceed the upper edge of the bistable window and convert NANOG-high facing cells. Against this: converted cells stop secreting, which lowers the cavity again, so the conversion may limit itself; and I do not know the window's position in these units with confidence.
- **D8, D9:** uptake by up to three quarters of the embryo's cells should hold the cavity near the level set by secretion over uptake, which I estimate close to the resting level. Whether the small remaining excess converts anything is a coin flip.
- **D1:** the routed network with reading is new code; the earlier study finished 25 of 25 to t = 48.

## Analysis fixed in advance

Scoring is `score()` in `benchmarks/blastocyst_cavity_sensing.py`. An independent verifier, `reviews/2026-12-07-claude-cavity-sensing-verify.py`, written and pinned before registration, recomputes every outcome and prints tables at t = 24, 30, 36 and 42. Descriptive: transitions, readings of facing cells by class, cavity level, GATA6-high fractions facing and away, cavity size and placement (to see whether any fate change feeds back on shape).

## Limits known in advance

- One step (0.125); κ, σ and the exchange factor are illustrative, not measured; `apical_no_uptake` is deliberately unphysical.
- Envelope constants and the filling rate are unverified.
- Reading weights use face area only; receptor numbers, binding and saturation are not modelled.

## Build record

Filled in below at registration.

- 7 December, about 12:35 EST: build check passed (`check`: history 1316 at step 0.5 to t = 42 in `none`, `apical`, `apical_no_uptake`; all three finished; 645 s; no outcome printed). Scoring tests 4 passed; `tests/test_cavity_ligand.py` 10 passed. One scoring-test expectation of mine was wrong (a table case where D8 is true) and was corrected before registration; the scorer was not changed.
