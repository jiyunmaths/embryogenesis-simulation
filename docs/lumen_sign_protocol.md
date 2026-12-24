# Lumen sign: protocol (lumen-sign-v1)

Drafted and built 11 December 2026 and registered before any outcome. Runner `benchmarks/lumen_sign.py`;
tests `tests/test_lumen_sign_study.py`; independent verifier `reviews/2026-12-11-claude-lumen-sign-verify.py`,
written before outcomes.

## Question

Does the frozen reference model give the sign of the lumen experiments of Ryan et al. 2019 (Dev Cell 51:684)?
In mouse embryos:

- **Smaller lumen.** Shrinking the lumen from E3.5 to E4.0 reduced primitive-endoderm (PrE)
  specification. Ouabain lowered Gata4 and Sox2; holding the volume with a needle lowered PrE and left
  the epiblast as it was.
- **FGF4 into the lumen.** Specification sped up: Sox2 and Gata4 both rose.
- **FGF-receptor inhibitor into the lumen.** Gata4 fell.

The authors read this as the lumen delivering FGF4 to the inner cells.

In the model the cavity is a ligand compartment that exchanges with the cells facing it. Cells neither
secrete into it nor read it directly (`cavity_secretion = cavity_sensing = 0`). A growing cavity
therefore draws ligand from the cells. In history 1313 of cavity-growth-rescue-v1, slower early
growth turned 10 NANOG-high daughters to GATA6, and the dense replay showed the ligand signal carried
the change. That is the opposite sign to the embryo's. This study asks whether the sign holds across
histories and perturbations, and whether the model's existing secrete-and-read options change it.

## Arms

Frozen reference model (`rm.params`), early clock (pump on at 32 cells, capacity 4.813 µm³/s),
step 0.125, end 34.5, 64 cells. Couplings on: moving cells, cavity as a pocket body, shell envelope,
ligand compartment, fates with commitment memory, identity feedback on mechanics. Every arm is paired
by history with its control.

| arm | change | histories | compared with |
|---|---|---|---|
| control | none | 1311–1320 | — |
| hold_late | pump capacity ×0 from t = 18.625 (64 cells), so the water solver holds total water constant: growth stops (like deflation, without removing fluid) | 1311–1320 | control |
| half_late | pump capacity ×0.5 from t = 18.625 | 1311–1315 | control |
| fgf_early | ligand added to the cavity at t = 12.125 (44 cells) up to 10× the mean cell-site level, booked as production | 1311–1315 | control |
| trap | cavity ligand decay 50× the tissue rate, whole run (stand-in for the luminal inhibitor: the lumen removes ligand) | 1311–1315 | control |
| control_res | cells secrete into and read the cavity (`cavity_secretion = cavity_sensing = 1`, uptake on) | 1311–1315 | control |
| hold_late_res | control_res with hold_late | 1311–1315 | control_res |

That makes 45 runs. Histories 1316–1320 have not been run at step 0.125 before. They are added to
the main test (control and hold_late) to give ten pairs. The pump cut and the bolus are in a runner
subclass; the trap and secrete-and-read arms use model options; no model file is edited. Tests show:

- each arm equals the reference model until it acts;
- the pump cut stops growth;
- the bolus keeps the ligand ledger closed.

GPU energy gradient on the GTX 1080 Ti, 4 workers, low priority. The build check runs history 1321
at step 0.5 and prints no outcome.

## Measures

At the end (t = 34.5, 64 cells), unless stated:

- counts of NANOG-high, GATA6-high and undecided cells, and the undecided count at t = 18.625;
- mean NANOG and GATA6 concentration over all cells, comparable to marker intensity;
- cavity water at t = 18.625 and at the end;
- mean ligand level read by the cells over t 18.625–34.5 (mechanism).

The model has almost no inner cells, so all cells are counted. The embryo data are ICM cells.
"Below" and "above" mean strictly, paired by history.

## Forecasts

| | statement | p |
|---|---|---|
| L1 | all 45 runs complete and clean | 0.60 |
| L2 | hold_late: water at the end ≤ 1.05 × water at t = 18.625, all 10 | 0.85 |
| L3 | hold_late: GATA6-high below control in at least 6 of 10 (the embryo's sign) | 0.10 |
| L4 | hold_late: GATA6-high above control in at least 6 of 10 (dilution sign) | 0.35 |
| L5 | hold_late: GATA6-high within 1 of control in at least 6 of 10 (no effect) | 0.50 |
| L6 | hold_late: mean GATA6 above control in at least 8 of 10 | 0.60 |
| L7 | hold_late: mean ligand read over t 18.625–34.5 above control in at least 8 of 10 | 0.80 |
| L8 | half_late: mean GATA6 between control and hold_late (inclusive) in at least 4 of 5 | 0.60 |
| L9 | fgf_early: GATA6-high above control in at least 4 of 5 | 0.60 |
| L10 | fgf_early: NANOG-high above control in at least 3 of 5 (the embryo's Sox2 rise) | 0.10 |
| L11 | fgf_early: undecided at t = 18.625 below control in at least 3 of 5 (faster specification) | 0.35 |
| L12 | trap: GATA6-high below control in at least 4 of 5 (the embryo's inhibitor sign) | 0.80 |
| L13 | control_res: GATA6-high within 2 of control in at least 4 of 5 | 0.60 |
| L14 | hold_late_res: GATA6-high below control_res in at least 3 of 5 (the embryo's sign) | 0.20 |
| L15 | no lumen-size arm gives the embryo's sign: L3 false, half_late not below control in at least 3 of 5, L14 false | 0.80 |

**Reasoning.**

- **A growing cavity is a ligand sink.** Stopping growth should leave more ligand with the cells
  (L7), push GATA6 up (L4, L6) or do nothing once fates are committed (L5). The embryo's sign needs
  the opposite (L3).
- **The bolus** should push cells to GATA6 and away from NANOG (L9, L10).
- **The trap** strengthens the sink, giving the embryo's inhibitor sign by the same mechanism (L12).
  The 7 December compartment study already showed GATA6 loss with decay at the tissue rate, so L12
  is near-forced.
- **Secrete-and-read** was fate-neutral with uptake on (cavity-sensing-v1, L13). Whether it flips
  the size sign is open (L14).

## Rules of the study

One run of each job; failures kept; no rescue; post hoc analysis labelled.

Not blind. I know the direction of the Ryan results and the 1313 result. Histories 1311–1315 have
been run under the reference before; 1316–1320 have not at this step. The comparison is to the sign
of published results, not to data from the closed sets.

Limits:

- The model counts all cells, while the embryo data are ICM cells.
- hold_late holds the volume without removing fluid or ligand, so it is not a needle deflation.
- The trap is a ligand sink, not a receptor block.
- The bolus dose is a model choice.
- Stage mapping: t = 18.625–34.5 is the model's 64-cell stage, standing for E3.5–E4.0.
