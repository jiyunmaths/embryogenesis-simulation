# Embryogenesis in 3D

A mechanistic simulation of the preimplantation mouse embryo, from the zygote to 128 cells. The project asks how much of early development one model can reproduce when **cell identity**, **signalling** and **shape symmetry breaking** run in the same simulation and can act on one another.

**Status, 16 December 2026.** One configuration shows the three outcomes together at embryo scale, first in five exploratory histories and now in a registered confirmation on five histories it was never tuned on (20 of 24 forecast items true). It is **not yet a unified model**, and its shape readings are **not converged in the time step**: halving the step adds 8–10 strictly inside cells. Details are in [where the project stands](#where-the-project-stands) and in the [manuscript draft](manuscript/introduction_methods.md) ([PDF](manuscript/main.pdf)).

![The current best configuration at 128 cells in five histories: a cavity on one side, an inner mass on the other, NANOG-high cells deep and GATA6-high cells lining the cavity.](manuscript/figures/coupled-embryo-map.png)

*The current best configuration at 128 cells (exploratory). Discs are cell centroids near a plane through the cavity and the inner mass; they do not show cell shape.*

[Objective](#scientific-objective) · [Model](#the-model) · [Established results](#what-registered-studies-have-established) · [Best configuration](#the-current-best-configuration-exploratory) · [Gaps](#open-failures-and-gaps) · [Running](#running) · [Earlier work](#earlier-work-september-to-november-2026)

## Scientific objective

The target is a **mouse blastocyst**: a fluid cavity to one side, an inner cell mass (ICM) on the other, trophectoderm (TE) around both, and within the ICM two fates, epiblast (NANOG-high) and primitive endoderm (GATA6-high), in about equal numbers, with the primitive endoderm lining the cavity.

Three outcomes are tested, each with the other two switched on:

| Objective | What the model must produce |
| --- | --- |
| Cell identity | TE against ICM; within the ICM, NANOG-high against GATA6-high, at the embryo's stages and proportions |
| Signalling | Fates set through FGF4 exchange between cells, with the embryo's stage-dependent response when the signal is blocked or added |
| Shape symmetry breaking | One cavity of embryo volume, off-centre; an inner mass of embryo number on the opposite side, in two layers |

A model counts as **unified** when it meets five conditions:

- **A. One model.** One parameter set and one clock from the zygote, with no hand-set switches.
- **B. Outcomes together.** Each outcome arises with the others switched on, on histories it was not tuned on.
- **C. Couplings.** Each coupling known in the embryo is present with the right sign.
- **D. Perturbations.** Perturbations it was not fitted to come out right.
- **E. Numerics.** Results survive a finer step, repeat runs and conservation checks.

## Where the project stands

| Condition | Status |
| --- | --- |
| A. One model | **No.** Thirteen elements of the best configuration are hand-set or fitted; five were fitted to the data they are scored against. |
| B. Outcomes together | **Partly.** Five of five histories in exploratory runs (two were tuned on), and the registered confirmation on five new histories holds on identity timing, the late inhibitor response, the one-sided inner mass and layering. It fails on lineage independence and on the inside count at 64 cells. |
| C. Couplings | **Partly.** Of seven links, three are present (one through fitted rules), one is present by construction, three are missing. |
| D. Perturbations | **Untested** on the best configuration. The one cavity-size test on the reference model came out wrong-signed. |
| E. Numerics | **Partly.** Water and ligand are conserved and fates survive a repeat run and half the step. Shape does not: half the step moves the strict inside count by 8–10 cells (confirmation item K24, false). Trajectories are chaotic after 32 cells (2–6 inside cells of run-to-run noise). |

The fullest account is the [deep review of 15 December](reviews/2026-12-15-claude-unified-model-deep-review.md).

## The model

Each run starts from one cell with a single early fluctuation and follows seven rounds of division. One time unit is 1.6 h, which gives a doubling time of 12–13 h from 32 cells on.

```mermaid
flowchart LR
    S[Signalling: FGF4-like ligand, conserved, exchanged through contacts] -->|ligand reading| I[Identity: NANOG / GATA6 network with commitment memory]
    I -->|NANOG-high cells secrete| S
    G[Shape: cells, contacts, cavity] -->|contact areas and cavity compartment| S
    I -->|fitted tension rules| G
    G -.->|position sets TE or ICM class, read but not yet used| I
```

| Part | What it is | Code |
| --- | --- | --- |
| Cells | Compartments of a power diagram inside a sphere, with a tension on every face and prescribed volumes. Cells are convex and the embryo outline is a sphere by construction. | `embryo/live_cavity.py`, `embryo/power_cell_batch.py` |
| Water and cavity | Pumped fluid opens a pocket on one contact (lens law); the pocket becomes its own compartment and inflates against the Laplace pressure of the outer surface. Inflow is capped by a pump capacity (17.33 pL/h). | `embryo/lens_hydraulics.py`, `embryo/pocket_body.py` |
| Gene network | NANOG and GATA6 in each cell, after Saiz et al. 2020, coupled through a ligand that is tracked as an amount. | `embryo/regulation.py`, `embryo/extracellular_amount.py` |
| Commitment memory | A per-cell memory of GATA6 that keeps a cell's fate when the signal is blocked. | `embryo/live_cavity.py` |
| TE/ICM switch | A position-driven switch read from polarity. It labels cells but does not yet gate anything. | `benchmarks/trophectoderm_layer.py` |
| Frozen reference | The settings fixed on 9 December for identity work. | `embryo/reference_model.py`, [notes](docs/reference_model.md) |

Equations and parameter values are in the [manuscript methods](manuscript/introduction_methods.md).

## What registered studies have established

The studies below registered their comparisons before inspecting outcomes. The protocols and assessments are in `docs/`.

**Shape**

- **One cavity forms without coarsening** when the intercellular gap is 50 nm and the pump ramps over an hour or more. Its position is decided by sub-percent differences between contacts and is not a prediction. [Nucleation race](docs/blastocyst_nucleation_race_assessment.md), [pocket body](docs/blastocyst_pocket_body_assessment.md)
- **A shell law for the outer surface gives one cavity to one side** in nine of ten histories, five of them unseen. [Shell cavity](docs/blastocyst_shell_cavity_assessment.md)
- **Cavity growth is pump-limited.** A fixed pump capacity with the measured membrane permeability fills the cavity at 17.33 pL/h on the embryo's clock. [Inflow limit](docs/inflow_limit_assessment.md), [pump capacity](docs/pump_capacity_assessment.md)
- **Earlier tension tests struggled to retain an inner mass.** Fewer inner cells stayed covered as cavity volume increased in those models. In a separate deflation test, some original inner lineages regained durable coverage, and most stayed exposed. [Inner cells](docs/inner_cells_assessment.md), [oriented division](docs/oriented_division_assessment.md), [sealed outer layer](docs/sealed_outer_layer_assessment.md), [volume comparison](docs/inner_retention_volume_assessment.md), [deflation](docs/inner_expulsion_deflation_assessment.md)
- **Cavity volume affects how long inner descendants stay exposed.** All 16 runs passed in a matched test of the earlier faster-clock controls in histories 1401 and 1402. Each history started both timesteps from the same saved 64-cell state. At about 199 pL, zero of four holds produced sustained exposure through 128 cells. At 350 pL, three of four developed new sustained exposure after the hold began, immediately after division. Continued filling gave first onsets around 292–335 pL, with variation between identical repeats. An episode required at least 1 µm² of exterior face area on the same descendant for one model time unit at saved observations. Both holds improved strict anatomical coverage at the endpoint in every matched comparison. [Cavity-volume and exposure assessment](docs/mouse_blastocyst_exposure_volume_assessment.md)

**Identity and signalling**

- **Two fates need only ligand exchange.** Block it and every cell turns NANOG-high in two time units; restore it and two fates form again. [Scorecard](docs/coupled_objectives_scorecard_assessment.md), [fate response](docs/fate_response_assessment.md)
- **A commitment memory with a spread between cells gives the embryo's graded inhibitor response.** The frozen reference scores 7.2 points of effect error on the four open Saiz litters. The noise floor of those litters is about 7 points and an exposure-hours baseline scores 13.8. [Graded commitment](docs/commitment_graded_assessment.md), [noise floor](reviews/2026-12-09-claude-benchmark-noise-floor.md)
- **Fates are inherited through division to 128 cells** (320 of 320). [Division to 128](docs/division_128_assessment.md)
- **The TE/ICM class can be read from polarity** with a lag of 3–4 time units. [Trophectoderm layer](docs/trophectoderm_layer_v2_assessment.md)

**Coupling**

- **In the reference model the objectives are only loosely coupled.** Fates settle before the cavity opens, and an early cavity leaves them unchanged in four of five histories. [One clock](docs/one_clock_assessment.md)
- **The cavity does not act on fate.** Where it shifts expression at all, the sign is opposite to the embryo's. [Lumen sign](docs/lumen_sign_assessment.md)

## The current best configuration (exploratory)

Since 13 December the work has been an unregistered search: about 35 batches of model variants, tuned on histories 1313 and 1314 and then run on 1311, 1312 and 1315. The best configuration is arm `layer_combo` of batch `k2` in [`benchmarks/explore_retention.py`](benchmarks/explore_retention.py).

| Target | Embryo | Model, five histories | Verdict |
| --- | --- | --- | --- |
| Strictly inside cells at 32 cells | 11 | 8.5–10.0 | Close |
| Strictly inside cells at 64 cells | 22 | 14.8–16.2 | **Fail** |
| Cavity volume at 64 cells | 149 and 244 pL (two examples) | 198–209 pL | In range |
| Cavity volume at 128 cells | 335 and 525 pL (two examples) | 468–486 pL | In range |
| Inner-mass number near 128 cells | 23–46, median 39 | 32–35 inside; 36–44 by class | Pass |
| Inner mass on one side | yes | cosine against the cavity −0.98 to −1.00 | Pass |
| Two layers | complete later in the embryo | deep cells all NANOG-high; lining 80–100% GATA6-high | Pass, too early |
| NANOG / GATA6 / undecided at 32–63 cells (%) | 15 / 1 / 84 | 4 / 2 / 95 | Pass |
| Same at 64–89 cells | 17 / 35 / 48 | 29 / 34 / 37 | **NANOG excess** |
| Same at 90–119 cells | 38 / 50 / 12 | 43 / 49 / 7 | Pass |
| Same at 120 cells and over | 48 / 47 / 5 | 48 / 50 / 1 | Pass on average; 32–58% NANOG between histories |
| Late inhibitor block, litter 032514_R4 | +0.16 | +0.19 (0.11 to 0.27) | Pass on average |
| Late inhibitor block, litter 051514_R3 | +0.23 | +0.28 (0.16 to 0.38) | Loose |

Embryo values come from the open Saiz calibration subset, Niwayama et al. 2019 and Ryan et al. 2019. The table and its figures are regenerated from saved runs by [`manuscript/make_figures.py`](manuscript/make_figures.py).

**Confirmation (registered, finished 16 December).** `coupled-lead-confirmation-v1` ran the configuration unchanged on histories 1501–1505, which no earlier run had used, against 24 forecast items ([protocol](docs/coupled_lead_confirmation_protocol.md), [assessment](docs/coupled_lead_confirmation_assessment.md)). All 23 runs were clean, 20 items were true and 4 false, the Brier score was 0.142, and an independent recount script agrees with the study's own score.

| Reading | Embryo | Confirmation, five new histories | Item |
| --- | --- | --- | --- |
| NANOG / GATA6 / undecided at 32–63 cells (%) | 15 / 1 / 84 | 3 / 2 / 95 | true |
| Same at 64–89 cells | 17 / 35 / 48 | 23 / 30 / 47 | true (forecast 0.15) |
| Same at 90–119 cells | 38 / 50 / 12 | 41 / 44 / 15 | true |
| Same at 120 cells and over | 48 / 47 / 5 | 49 / 47 / 4 | true |
| Late inhibitor block, litter 032514_R4 | +0.16 | +0.20 (0.13 to 0.27) | true |
| Late inhibitor block, litter 051514_R3 | +0.23 | +0.29 (0.25 to 0.36) | true, narrowly |
| Four-litter inhibitor error (points) | noise floor about 7 | 9.9 (limit 10) | true, narrowly |
| Fates independent of the 32-cell ancestor | yes | 1 of 5 histories | **false** |
| Strictly inside cells at 64 cells | 22 | 13.5–17.5 | **false** (expected) |
| Strictly inside cells at 128 cells | — | 18.1, 19.7, 26.2, 21.6, 26.3 (limit 20 in four of five) | **false** |
| Inside cells at 128 cells | 23–46 | 25–40 | true |
| Inner mass opposite the cavity | yes | four of five (cosine −0.98 to −1.00; one at −0.87) | true |
| Cavity volume at 128 cells | 335–525 pL | 475–486 pL | true |
| Deep cells NANOG-high, lining GATA6-high | — | four of five on each | true |
| Repeat run and half step: fates | — | NANOG share moves by at most 0.016 | true |
| Half step: strictly inside cells at 128 cells | — | 27.9 and 27.6 against 18.1 and 19.7 | **false** |

What it means:

- **Carried over to unseen histories:** identity timing, the late inhibitor response, the one-sided inner mass and the layering.
- **Not converged:** the inside counts depend on the time step. The protocol fixed in advance that no claim from this configuration is settled until that is resolved, so the shape numbers above are provisional.
- **Fates are partly clonal** on the new histories. The random draw at each division that was meant to prevent this does not do so reliably.
- **Read after the outcome (not scored):** the number of ICM-class cells never changes under a block, and an early block empties the interior of the inner mass. Both are opposite to the open embryo data, where the inner mass is larger under the inhibitor.

## Open failures and gaps

1. **Identity ignores position.** About two thirds of the cells that take a NANOG or GATA6 label are TE-class cells, and every cell secretes and reads the ligand. A position gate is being built in [`benchmarks/explore_gate.py`](benchmarks/explore_gate.py); from here on fates are scored on ICM-class cells only.
2. **The cavity does not act on fate.** In the embryo, cavity expansion promotes primitive endoderm (Ryan et al. 2019).
3. **Signalling does not act on the size of the inner mass.** In the four open inhibitor litters the inner-mass share rises by 10 to 20 points under the block at equal total cell number. The model shows no change.
4. **Too few inside cells at 64 cells** (15–16 against 22).
5. **Layering is a fitted rule.** A tension keyed to the fate label sorts cells at once; the embryo sorts over about a day.
6. **Timing rests on two devices with no mechanism**: a slower reaction clock near balance and a step in ligand sensitivity at 64 cells.
7. **Fates are clonal unless a random draw is added** at each division, which is in tension with deriving identity from one early fluctuation.
8. **No blind test against embryo data.** Every target comes from one open calibration set. The late Saiz litters are held out and unopened.
9. **Numerics.** Identical runs diverge after 32 cells; layering needs four relaxation sweeps per step; the cavity pressure is about twice the embryo's by a desk estimate.
10. **Missing biology**: cell death, unequal cycle lengths, growth past 128 cells, microlumina that coarsen, cavity collapse cycles.
11. **Code and records.** The best configuration is a chain of study subclasses, not one module. Work since 9 November is not committed. [`docs/current_state.md`](docs/current_state.md) and [`docs/plan.md`](docs/plan.md) still describe the earlier model.

## How evidence is produced

- **Histories.** One run from the zygote with one seed is one developmental history, and histories are the units of replication.
- **Registered studies** fix the runner, readouts, pass rules and any probability forecasts before outcomes, pin source files by hash, preserve failures, and use an independent recount.
- **Exploratory screens** are labelled as such and live under `output/benchmarks/explore-*`. A variant that matches needs a registered confirmation on histories it was not tuned on.
- **Held-out data.** Only the calibration part of the Saiz data is read ([benchmark notes](benchmarks/stage_response/README.md)). The late litters and the FGF4-addition data stay closed until the model is frozen.

## Running

Install with Python 3.10 or newer; the live model also needs PyTorch, and a CUDA GPU for the batched energy gradient.

```bash
python -m pip install -e '.[test]'
```

Run the frozen reference model on one history (CPU, slow):

```bash
PYTHONPATH=. python -c "from embryo import reference_model as rm; r = rm.model(1313).run(); print(r['snapshots'][-1]['labels'])"
```

Run the current best configuration on one history (about two hours on a GTX 1080 Ti):

```bash
PYTHONPATH=. python -m benchmarks.explore_retention run --batch k2 --arms layer_combo --seeds 1313 --end 27 --workers 1 --max-wall 9000
```

Regenerate the manuscript figures and numbers from saved runs:

```bash
PYTHONPATH=. CUDA_VISIBLE_DEVICES= python manuscript/make_figures.py
```

Simulation output is written under `/mnt/data4/Documents/Python/embryogenesis-simulation/output` ([data storage](docs/data_storage.md)).

## Repository map

| Path | Contents |
| --- | --- |
| `embryo/` | Model code |
| `benchmarks/` | Study runners, one per study, and the exploratory runners |
| `docs/` | Protocols and assessments of every study, design notes |
| `reviews/` | Independent recount scripts and dated reviews |
| `manuscript/` | Draft paper, figures and build scripts ([guide](manuscript/README.md)) |
| `tests/` | Unit and reproduction tests |
| `archive/` | Earlier snapshots, including the [previous README](archive/readme/README-2026-12-06.md) |

## Earlier work (September to November 2026)

The project began with a different model: phase-field cells with abstract activator–inhibitor chemistry on the changing contact network, followed by studies of a regulatory circuit on reduced cell graphs. That work established conditional chemical pattern formation and maintenance in three developmental histories, a difference between starting and keeping a pattern, and conditional memory of regulatory state through prescribed divisions. It did not establish biological identity or a shape axis, and the live model above replaced it for the blastocyst target.

- The [previous README](archive/readme/README-2026-12-06.md) gives those claims and their limits in full.
- The [signalling-only manuscript of 9 November](manuscript/archive/before-coupled-model-2026-12-15/introduction_methods.md) is archived with its evidence.
- The [results ledger](docs/results_ledger.md) and [lab notebook](docs/lab_notebook.md) keep the detailed record. The [earlier model description](docs/model.md) and [running notes](docs/running.md) apply to that model.
