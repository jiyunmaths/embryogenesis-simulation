# Lumen sign: assessment (lumen-sign-v1)

Run 11 December 2026, registered 11:41, before any run. 45 of 45 runs finished; 44 are clean.
`control-1317` touched the embryo surface briefly (cavity surface area 0.0026). The independent
verifier (`reviews/2026-12-11-claude-lumen-sign-verify.py`) matches `summary.json`. Forecasts: 13 of
15 on the forecast side, Brier 0.127. The misses are L1 (one unclean run) and L9 (the bolus).

Couplings on: moving cells, cavity as a pocket body, shell envelope, ligand compartment, fates with
commitment memory, identity feedback on mechanics, early clock with pump capacity. 64 cells.

## Result

**The frozen model does not give the embryo's sign for lumen size.** Stopping cavity growth at 64
cells raises GATA6 slightly in every history; in embryos (Ryan et al. 2019) a smaller lumen lowered
PrE. The shift is far too small to change any label, because fates are already committed by 64 cells
in this model.

A lumen that destroys ligand (the trap) wipes out GATA6, which matches the embryo's inhibitor sign. A
one-off ligand bolus into the lumen does almost nothing. The model's existing options that let cells
secrete into and read the cavity do not change the size sign.

| arm (vs its control) | cavity at end, pL | GATA6-high change, per history | mean GATA6 change | mean ligand read, t 18.6–34.5 |
|---|---|---|---|---|
| hold_late: growth stopped at 64 cells (10 histories) | 254 vs 695 | 0 in 10/10 | +0.09 to +0.15 in 10/10 (about +3–4%) | +5% in 10/10 |
| half_late: half pump from 64 cells | 474 vs 695 | 0 in 5/5 | +0.05 to +0.08 (half the hold effect) | +3% |
| fgf_early: 10× ligand bolus into the lumen at 44 cells | 695 | 0,0,+6,0,0 | +0.48 in 1313, about 0 elsewhere | about 0 |
| trap: lumen ligand decay ×50, whole run | 695 | −32,−32,−25,−23,−32 | −2.8 to −3.4 (GATA6 gone) | 5.5 → 0.5 |
| control_res: cells secrete into and read the lumen | 695 | 0,0,−3,0,0 | ±0.05 (−0.20 in 1313) | about 0 |
| hold_late_res: secrete-and-read plus growth stopped | 254 vs 695 | 0,0,+1,0,0 | +0.10 to +0.14 | +5% |

- **The mechanism is dilution.** With growth stopped, the cells read 5% more ligand (L7) and
  express about 3–4% more GATA6 and 3–6% less NANOG, in every history. Half the pump gives half the
  shift (L8). The sign is the opposite of the embryo's (L3 false, L15 true).
- **No labels move after 64 cells.** NANOG-high and GATA6-high counts are identical to the control in
  all 15 lumen-size runs. They are within one in hold_late_res (L5). Fates in this model are settled
  before the 64-cell stage; in embryos PrE is specified between E3.5 and E4.5.
- **The lumen is strong as a sink and weak as a source.** The trap removes ligand continuously from
  cavity onset and turns every cell NANOG-high in four histories (1314 keeps 9 GATA6-high). The bolus
  added 25 units to the lumen at 44 cells, ten times the cell-site level, and changed labels only in
  1313. A single pulse leaks away into the tissue without moving committed cells; a continuous sink
  does not.
- **Secrete-and-read** (`cavity_secretion = cavity_sensing = 1`) is fate-neutral in four histories
  (L13). It keeps the dilution sign when growth stops (L14 false).
- **History 1313** is the sensitive history again (the bolus, secrete-and-read). It is also the only
  history in which cavity-growth-rescue-v1 changed labels.

## What this means

1. The model's cavity–signal link runs the wrong way for size. A bigger lumen dilutes the ligand the
   cells read. In the embryo a bigger lumen helps PrE. The existing options (secrete into or read
   the cavity) do not reverse it.
2. The model's fates also settle too early to respond to anything after 64 cells. Even a correct
   lumen rule could not act on labels in the window where the embryo is sensitive. The two problems
   are linked: a lumen-delivered FGF4 route needs cells that are still undecided when the lumen
   grows.
3. What would give the embryo's sign:
   - FGF4 delivered into the lumen by epiblast cells, read across the ICM–lumen interface, with
     exposure growing as the interface grows;
   - plus specification that is still open at 64 cells.
   That needs the TE/ICM identity layer (only ICM cells decide) and later commitment. This is step 4
   of the 11 December plan.
4. Nothing is ported into the model.

## Limits

- All cells are counted; the embryo data are ICM cells.
- hold_late holds the volume without removing fluid or ligand, so it is not a needle deflation.
- The trap is a ligand sink, not a receptor block.
- The bolus dose and timing are model choices.
- The 64-cell window stands for E3.5–E4.0.
- 1316–1320 were new at this step; the result is the same in all ten histories.
