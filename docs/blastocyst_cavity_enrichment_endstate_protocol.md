# Cavity enrichment and end state: can secretion into the cavity enrich it, and where does the embryo settle by t = 48?

Claude session, 7 December 2026. Drafted, built, registered and run in one go (user: "ok, start with 3 and 4"). Study `blastocyst-cavity-enrichment-endstate-v1`. Registration time and file hashes are in `registration.json` in the output folder `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-cavity-enrichment-endstate-v1/`.

## Questions

1. **Enrichment.** In [`blastocyst-cavity-ligand-compartment-v1`](blastocyst_cavity_ligand_compartment_assessment.md) the cavity sat at the mean ligand level of the cells facing it, because cells secrete only into their own site. Embryos are reported to accumulate ligand in the cavity (from memory, unverified). If cells also secrete into the cavity, does it hold more ligand than its neighbours, and does that reach cell fates?
2. **End state.** Every earlier run stopped at t = 30 with the cavity still growing. Carried to t = 48, does the cavity stop, where does it sit, and does the fate split survive?

## What is new in the model

- `cavity_secretion` (κ): a cell sends a share κ × (area of its surface on the cavity ÷ its whole surface) of its secretion into the cavity, at most all of it. κ = 0 is the earlier behaviour, κ = 1 is secretion spread evenly over the surface, κ = 5 is secretion directed at the cavity. Total secretion is unchanged.
- `cavity_exchange`: factor on the cell–cavity ligand conductance. The conductance law for a cell–cavity face was carried over from cell–cell contacts and has no independent basis; the earlier study showed it is fast enough to keep the cavity within 1% of its neighbours.
- A run that fails now keeps its history up to the failure, so results at t = 30 survive a later failure.

## Design

Live model in lens mode with pocket bodies, shell envelope, wall tension 0.34 mN/m, cavity ligand compartment with no decay (the default), 50 nm gap, 3% seed spread, step 0.125, zygote to t = 48, histories 1311–1315. 25 runs.

| Arm | Change |
|---|---|
| `none` | pump off, no cavity |
| `plain` | none (κ = 0) |
| `iso` | κ = 1 |
| `iso_slow` | κ = 1, cell–cavity exchange × 0.1 |
| `directed_slow` | κ = 5, cell–cavity exchange × 0.1 |

**Enrichment** is the cavity's ligand concentration divided by the mean over the cells facing it. "Changed" is a different class from the `none` run of the same history at the same time.

## What was seen before registration

- Earlier studies to t = 30: with κ = 0, no cell changes and enrichment 0.99–1.00.
- Unit tests on eight cells: κ = 5 with exchange × 0.1 enriches the cavity by more than 5% and the ledger closes.
- A feasibility check on history 1316 at step 0.5 to t = 48 in `none` and `directed_slow`, reporting only whether each run finished (see the build record).
- No run past t = 30 and no run with κ > 0 on the study's histories was inspected.

## Gates

- **Complete:** finishes at t = 48 (which includes the model's ligand and water conservation checks), clean solver, independent water ledger closed to 10⁻⁵ of the water moved, envelope volume error below 10⁻⁹, no body on the embryo surface; no water in `none`; one body holding at least 80% of the water elsewhere.
- **Reached t = 30:** the run got to t = 30 with a body whose ligand is tracked, whether or not it failed later. Forecasts at t = 30 need only this, so they are not gated by the water ledger; a late failure is reported with them.

## Forecasts

At t = 30 (need "reached"):

| | Statement | p |
|---|---|---|
| N1 | `iso`: enrichment is 0.98–1.10 in every history | 0.70 |
| N2 | `iso_slow`: enrichment exceeds `iso` in every history | 0.85 |
| N3 | `directed_slow`: enrichment is at least 1.3 in every history | 0.60 |
| N4 | `directed_slow`: at most 2 cells changed in every history | 0.60 |
| N5 | `directed_slow`: GATA6-high cells facing the cavity hold more ligand than the same cells without a cavity, in every history | 0.65 |

At t = 48 (need "complete"):

| | Statement | p |
|---|---|---|
| N6 | All 25 runs are complete | 0.45 |
| N7 | `none`: class counts at t = 48 equal those at t = 30 in every history | 0.80 |
| N8 | `plain`: one body of 200–450 pL in every history | 0.55 |
| N9 | `plain`: the cavity is still growing (water at t = 48 more than 2% above t = 46) in every history | 0.75 |
| N10 | `plain`: at most 2 cells changed in every history | 0.60 |
| N11 | `plain`: the cavity is to one side (far-side tissue at least 3 times the near side) in at least 4 of 5 | 0.65 |
| N12 | `directed_slow`: GATA6-high cells are at least as many as without a cavity, in every history | 0.60 |

Reasons:

- **N1–N3:** enrichment ≈ 1 + (secretion into the cavity) ÷ (exchange conductance × level). From the earlier decaying arm, a sink of about 0.3 in model units pulled the cavity 13% below its neighbours; evenly spread secretion supplies about 0.05, so about 2%; tenfold slower exchange multiplies that by ten, and directing secretion by about five more.
- **N4, N5, N12:** routing secretion through the cavity takes ligand from NANOG-high facing cells (the producers) and hands it to every facing cell alike, so GATA6-high facing cells gain and NANOG-high ones lose. Both shifts reinforce the existing class. All cells are already decided by t = 20.
- **N6:** nothing has been run past t = 30. Tissue over a cavity of several hundred pL becomes a few micrometres thick, where the geometry solver or the surface gate may fail.
- **N8, N9:** at 480 Pa the cavity fills at about 110 pL per hour against a 1,990 Pa pump stall; the shell law reaches about 1 kPa near 300 pL, so filling slows but should not stop by t = 48.
- **N7, N10:** fates without a cavity looked settled at t = 30; filling a growing cavity holds 2–4% of ligand.
- **N11:** nine of ten histories were to one side at t = 30; whether that survives a threefold larger cavity is untested, and the threshold here is new.

## Analysis fixed in advance

Scoring is `score()` in `benchmarks/blastocyst_cavity_enrichment_endstate.py`. An independent verifier, `reviews/2026-12-07-claude-cavity-enrichment-endstate-verify.py`, written and pinned before registration, recomputes every outcome and prints tables at t = 30, 36, 42 and 48. Descriptive: cavity volume, pressure and placement over time; transitions; ligand ratios; whether changed cells face the cavity.

## Limits known in advance

- One step only (0.125). Changed-cell counts were step-insensitive at t = 30 in two earlier studies; nothing is known past t = 30.
- Envelope constants, filling rate and both new ligand factors are unmeasured. κ = 5 and exchange × 0.1 are illustrative values chosen from the estimate above, not calibrated.
- The mechanics still does not stiffen the outer surface with stretch.

## Build record

Filled in below at registration.

- Model change: `cavity_secretion`, `cavity_exchange` in `embryo/live_cavity.py` (both neutral by default); `RoutedNetwork` and the secretion shares in `embryo/pocket_body.py`; `self.snapshots` kept on the model.
- Fast tests: `tests/test_cavity_ligand.py` (8, including a finite-difference check of the routed network's Jacobian and ledger closure with secretion into the cavity), `tests/test_blastocyst_cavity_enrichment_endstate.py` (4), `tests/test_pocket_body.py`, `tests/test_lens_hydraulics.py`. The archived-reference reproduction tests (`tests/test_live_cavity.py` with the slow and full flags) passed 10 of 10 after the default switch and the `grn_step` refactor.
- Feasibility check: history 1316, step 0.5, to t = 48, arms `none` and `directed_slow`: both finished. Passed through summary and scoring; asserts the arms are identical up to t = 18; no outcome printed.
- Copies of the three model files are saved in the output folder at registration.
