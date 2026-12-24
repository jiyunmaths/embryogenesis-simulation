# Cavity ligand compartment: with the cavity as its own ligand site, what does it do to cell fates?

Claude session, 7 December 2026. Drafted, built, registered and run in one go (user: "Yes, build it"). Study `blastocyst-cavity-ligand-compartment-v1`. Registration time and file hashes are in `registration.json` in the output folder `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-cavity-ligand-compartment-v1/`.

## Question

[`blastocyst-cavity-identity-v1`](blastocyst_cavity_identity_assessment.md) found that the cavity removes 9–24 GATA6-high cells per history, entirely through one rule: cavity water is added to the ligand capacity of the cells facing it. That rule makes the cavity a sink, because ligand decays in proportion to the space that holds it. This study replaces the rule with a compartment and asks what remains.

## The compartment (`cavity_ligand = "compartment"`)

- Each pocket body is one extra extracellular ligand site. Its capacity is its water volume.
- It exchanges ligand with every cell that shares a face with it, by the model's existing cell–cell law: conductance = `G_SCALE` × face area × R0 ÷ distance between sites. No new constant.
- Cells keep their own capacity (10% of cell volume). They secrete into and take up from their own site only.
- Ligand in the cavity decays at `cavity_ligand_decay` × the tissue's bulk rate. There is no uptake in the cavity.
- Lens water before promotion (under 1 pL) holds no ligand. A body starts empty. Merged bodies pool their ligand; a closed body's ligand returns to the cells.
- Ligand is conserved: the model's ledger now includes cavity ligand and a run fails if it does not close to 10⁻⁷.

Not modelled: secretion directed into the cavity, binding of ligand to matrix, or receptors placed on one side of a cell. Without one of these the cavity cannot hold more ligand than the cells around it.

## Design

Live model in lens mode with pocket bodies, shell envelope, wall tension 0.34 mN/m, 50 nm gap, 3% seed spread, zygote to t = 30, histories 1311–1315. Arms share one history until the pump starts.

| Arm | Cavity ligand rule | Steps |
|---|---|---|
| `none` | pump off, no cavity | 0.125 |
| `capacity` | archived rule (repeats the earlier study) | 0.125 |
| `stable` | compartment, no decay | 0.125, 0.0625 |
| `partial` | compartment, decay at a tenth of the tissue rate | 0.125 |
| `decaying` | compartment, decay at the tissue rate | 0.125 |

30 runs. "Changed" means a different class at t = 30 from the `none` run of the same history (step 0.125).

## What was seen before registration

- The earlier study's results for `none` and `capacity` at both steps (the `capacity` arm here is a deterministic repeat).
- Unit tests of the compartment on eight cells: ledger closes; a stable cavity fills to the mean level of its cells; a decaying one sits below them and lowers them by about 3%; cells with a stable cavity did not end where they would without it.
- No live run with a compartment was inspected. The build check prints no outcome.

## Gates

As in the earlier study (finish at t = 30, which includes the ligand ledger; clean solver; water ledger to 10⁻⁵; envelope error below 10⁻⁹; no body on the surface; no water in `none`; one dominant body elsewhere), plus: a compartment arm must report one cavity ligand value at t = 30.

## Forecasts

At step 0.125 unless stated.

| | Statement | p |
|---|---|---|
| C1 | All 30 runs pass the gates | 0.70 |
| C2 | `capacity` repeats the earlier counts of changed cells exactly (16, 24, 10, 10, 9) | 0.90 |
| C3 | `stable` changes at most 2 cells in every history | 0.55 |
| C4 | `decaying` changes at least 3 cells in at least 4 of 5 histories | 0.60 |
| C5 | `decaying` changes fewer cells than `capacity` in every history | 0.70 |
| C6 | Changed cells: `stable` ≤ `partial` ≤ `decaying` in every history | 0.55 |
| C7 | Every cell changed by `decaying` was GATA6-high without a cavity (and at least one cell changes) | 0.65 |
| C8 | `stable`: mean cell ligand at t = 30 is at least 0.9 of the no-cavity value in every history | 0.65 |
| C9 | `stable`: the cavity's ligand concentration at t = 30 lies between the lowest and highest of its facing cells, in every history | 0.55 |
| C10 | `stable`: the number of changed cells at step 0.0625 is within 1 of that at step 0.125, in every history | 0.70 |

Reasons:

- **C3, C8, C9:** a cavity without decay is not a sink at rest. Two things could still move cells: filling a cavity that grows at about 110 pL per hour takes ligand (I estimate under a tenth of the tissue's bulk loss), and the cavity links cells across it, which the eight-cell test showed can shift where cells settle.
- **C4, C5, C7:** a decaying cavity is the old sink reached through a finite conductance, so it should act in the same direction and less strongly. The eight-cell test gave only a 3% fall, so C4 is uncertain.
- **C6:** follows if decay is the only route; the linking effect could break the order.
- **C10:** changed-cell counts were identical between steps in the earlier study.

## Analysis fixed in advance

Scoring is `score()` in `benchmarks/blastocyst_cavity_ligand_compartment.py`. An independent verifier, `reviews/2026-12-07-claude-cavity-ligand-compartment-verify.py`, written and pinned before registration, recomputes every outcome. Descriptive: transitions, ligand ratios in facing and other cells, cavity concentration against its facing cells.

## Build record

- Model change: `cavity_ligand` and `cavity_ligand_decay` in `embryo/live_cavity.py`; the network step moved into a `grn_step` method (same arithmetic by default); compartment in `embryo/pocket_body.py`. Defaults leave existing behaviour unchanged; C2 tests that.
- Fast tests: `tests/test_cavity_ligand.py` (6), `tests/test_blastocyst_cavity_ligand_compartment.py` (4), `tests/test_pocket_body.py`, `tests/test_lens_hydraulics.py`.
- Build check: history 1316, step 0.5, to t = 23, in arms `none`, `stable` and `decaying`, through summary and scoring; asserts the arms are identical up to t = 18 and that cavity ligand is tracked; no outcome printed.
