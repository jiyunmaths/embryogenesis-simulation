# Cavity to identity: what does a growing cavity do to cell fates, and by which route?

Claude session, 7 December 2026. Drafted, built, registered and run in one go (user: "ok, start with 3"). Study `blastocyst-cavity-identity-v1`. Registration time and file hashes are in `registration.json` in the output folder `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-cavity-identity-v1/`.

## Question

In unregistered shell-law runs the numbers of NANOG-high, GATA6-high and undecided cells at t = 30 differed between mechanics variants of one history (for example 33:16:15 against 37:24:3 in history 1311). The cavity therefore reaches identity. This study measures how much, in which cells, when, and by which route.

The model gives the cavity two routes to the regulatory network (`signal` in `embryo/pocket_body.py`):

1. **Ligand capacity.** The cavity's water is added to the extracellular ligand capacity of the cells facing it, in proportion to face area. Cell capacity is 10% of cell volume, about 10 water units in total; a 100 pL cavity adds about 37 units. Ligand in facing cells is diluted.
2. **Geometry.** The cavity moves cells and replaces cell–cell contacts, which changes the contact conductances that carry ligand between cells.

Ligand does not cross the cavity from one facing cell to another except through this shared-capacity rule and the cell contacts. That is a modelling choice, not a result.

## Design

Live model in lens mode with pocket bodies, shell envelope law, wall tension 0.34 mN/m, 50 nm gap, 3% seed spread, zygote to t = 30, histories 1311–1315. Within one history and step, every arm is the same run until the pump starts at t = 18; arms differ only in the cavity.

| Arm | Change | Steps |
|---|---|---|
| `cavity` | none: the cavity as modelled (about 100 pL at t = 30) | 0.0625, 0.125 |
| `none` | pump off, so no contact opens | 0.0625, 0.125 |
| `small` | archived envelope term, so the cavity stalls at about 3 pL | 0.0625 |
| `nocapacity` | cavity water adds no ligand capacity (`cavity_ligand_capacity = 0`, new switch, neutral by default) | 0.0625 |

30 runs. A cell is NANOG-high, GATA6-high or undecided by the model's standard classifier. Cells are matched between arms by lineage address. "Changed" means a different class at t = 30 from the `none` run of the same history and step.

## What was seen before registration

- Class counts at t = 30 for the `cavity` setting at step 0.25 in all five histories, and for other mechanics variants in 1311 and 1313.
- Never seen: any run to t = 30 without a cavity, any `nocapacity` run, any per-cell comparison, any `small` run beyond t = 22. The shell-law study (`blastocyst-shell-cavity-v1`) was still running and unread when this study was registered; it holds `cavity`-arm class counts at these steps.

## Gates

A run is valid if it finishes at t = 30 with no solver warning, the independent water ledger closes (to 10⁻⁵ of the water moved), the envelope volume error is below 10⁻⁹ and no body touches the surface; the `none` arm must hold no water and have no opening; every other arm must end with one body holding at least 80% of the water. Each forecast is scored only if every run it uses is valid.

## Forecasts

At step 0.0625 unless stated.

| | Statement | p |
|---|---|---|
| I1 | All 30 runs pass the gates | 0.80 |
| I2 | The cavity changes at least 3 cells in every history | 0.70 |
| I3 | The small cavity changes at most 2 cells in every history | 0.50 |
| I4 | NANOG-high cells with the cavity are at least as many as without, in every history | 0.55 |
| I5 | Mean ligand concentration over cells at t = 30 is at most 0.7 of the no-cavity value in every history | 0.80 |
| I6 | Without ligand capacity the cavity changes fewer cells than with it, in at least 4 of 5 histories | 0.65 |
| I7 | The sign of the change in NANOG-high count (cavity minus none) is the same at steps 0.125 and 0.0625 in every history | 0.50 |
| I8 | Committed cells hold: of cells that, without a cavity, have the same decided class when the cavity opens and at t = 30, fewer than 10% (pooled) have another class with the cavity | 0.50 |
| I9 | Changed cells are more frequent among cells facing the cavity at t = 30 than among the rest (pooled) | 0.70 |
| I10 | In every history the first class difference from the no-cavity run appears only after the cavity exceeds 10 pL | 0.55 |

Reasons:

- **I2, I5, I6:** the cavity multiplies total ligand capacity about fivefold, loaded on the facing cells. Ligand drives the GATA6 side, so dilution should move cells, and mostly by this route.
- **I4:** less ligand favours NANOG, but ligand is made by NANOG-high cells, so the network can compensate. Weak.
- **I8:** the one-cell map has a wide bistable window, so decided cells should resist; but I do not know where a fivefold dilution puts them relative to the fold.
- **I3, I10:** a 3 pL cavity adds about 1 unit to 10. Against that, cell rearrangement is step-sensitive in 1313 and 1314, so a small mechanical disturbance may reorder cells and change classes without any dilution.
- **I7:** inner or outer status is not converged at these steps.
- **I9:** capacity is added to facing cells only, but contacts spread it and the cavity faces more than half the cells.

## Analysis fixed in advance

Scoring is `score()` in `benchmarks/blastocyst_cavity_identity.py`. An independent verifier, `reviews/2026-12-07-claude-cavity-identity-verify.py`, written and pinned before registration, recomputes every outcome. Descriptive, not scored: class transitions, changes over time against cavity volume, ligand ratios in facing and other cells, changes in inner status.

## Build record

- Model change: `cavity_ligand_capacity` in `embryo/live_cavity.py` and `embryo/pocket_body.py`, default 1 (no change to existing behaviour).
- Fast tests: `tests/test_blastocyst_cavity_identity.py` (4), `tests/test_pocket_body.py`, `tests/test_lens_hydraulics.py`.
- Build check: history 1316, step 0.5, to t = 23, in arms `none`, `nocapacity` and `small`, through summary and scoring; asserts that the arms are identical up to t = 18 and that `none` holds no water; no outcome printed.
