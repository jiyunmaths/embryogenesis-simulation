# Coupled objectives: how much progress so far

Written 11 December 2026 at about 23:30 EST, and saved on 12 December at the user's request. It answers this question:

> for the coupled three objectives of this project, especially the influence of shape to signalling and cell
> identity, and signalling and identity to shape, how much progress we have made so far

The answer is given as it was then. "Today" and "tonight" refer to 11 December. A short note at the end gives what
has happened since.

---

The model has every link between the three objectives, and each one can be switched off and measured. The links that
actually build a blastocyst are missing, too weak, or pointing the wrong way. Those are the ones where position tells
cells what to become, and where identity tells the tissue where the cavity and the inner cell mass go. Signalling →
identity works. Most of the remaining gap is in the links to and from shape. The target (an off-centre cavity with a
one-sided inner cell mass and fates that depend on position) has not appeared in any run yet.

## Shape → signalling and identity

| link | what we found | real embryo | status |
|---|---|---|---|
| Cell contacts carry the signal | Needed: with no exchange between cells, all 64 stay undecided. The spatial pattern isn't needed, though: with the signal fully mixed, every history still splits exactly 32:32, just with different cells. Geometry decides *which* cells, not how many. | Contacts carry FGF4 | Works |
| Cleavage history picks fates | Small asymmetries in the first divisions decide most fates. A tiny 1e-4 cue at the first cleavage gives a fully clonal 16:16 fate map. | Mouse embryos are regulative, not clonal | Works, but too deterministic |
| Inside vs outside → fate | Position has no effect: inner cells are a NANOG/GATA6 mix, and cells lining the cavity behave like outer cells. | Outside becomes trophectoderm, inside becomes ICM (Hippo/YAP) | **Missing.** The model has no trophectoderm/ICM identity. Codex's YAP readout is computed after the run and feeds nothing back. |
| Cavity → fate | The cavity can only dilute the signal. Stopping lumen growth raises GATA6 by 3–4%. Signal decay in the cavity loses GATA6 cells. Enriching the cavity only matters if cells read it without using it up. | A bigger lumen and luminal FGF4 favour primitive endoderm (Ryan 2019) | **Wrong sign** |
| Timing | Fates settle about one stage early, all at once, and before 64 cells. After that nothing the cavity does changes a label. | Fates resolve gradually over 32–100+ cells, after the lumen starts | **Wrong.** This blocks every late coupling. |

## Identity and signalling → shape

| link | what we found | real embryo | status |
|---|---|---|---|
| NANOG/GATA6 difference → cell–cell tension | It moves where the cavity first opens (10 of 10 histories) and slightly biases GATA6 cells to line it. It changes cavity size by under 4%. | Primitive endoderm sorts to the cavity surface | Present, weak |
| Where the cavity opens | Set by sub-percent margins among near-identical contacts (which faces pump, opening threshold, seed size) | Fluid gathers away from ICM–ICM contacts (Dumortier 2019) | Fragile |
| Polarity → going inside | The sign was backwards until today. With the embryo's sign, an apolar cell placed inward goes in (64/78) and a polar one doesn't (5/78). | Apolar cells internalise | Fixed, shown for single pairs |
| Inner/outer difference → cavity position | Every rule tried leaves the cavity central with the inner cells lining it: apolar contractility at 1.5–5×, cohesion, the seal, cavity-face contractility. | ICM sits on one side of the cavity | **Not achieved** |
| Signalling → shape directly | Only through identity (signal → fate → tension). Switching signalling off changes cavity water by about 1.5%. | Several direct routes | Indirect only |

## The shape target

- **One cavity:** solved. It is robust and survives cell divisions.
- **Off-centre:** it forms off-centre and stays to one side at about 100 pL (9 of 10 histories), with the few inner
  cells opposite. It re-centres as it keeps growing.
- **Making inner cells:** needs fully guided or radial divisions, which give 11–13 at 32 cells (embryos have about
  10–12).
- **Keeping inner cells:** needs a late cavity or the imposed seal.
- **Both together:** never achieved. With the seal, 18–25 inner cells survive, but they form a lining around a
  near-central cavity.

## What's holding it back

1. **No trophectoderm/ICM identity.** In the real embryo this is the main link from shape to identity, and it is also
   what positions the lumen. Building it means reopening the frozen identity calibration, which is currently scored
   on all cells rather than the ICM. That's your call.
2. **Fate timing.** Fates commit too early and in sync, so the cavity never gets a chance to influence them.
3. **The cavity → fate sign.** Fixing it needs an epiblast FGF4 source that inner cells read where they face the
   lumen.
4. **One-sidedness.** There is still no mechanism. Two tests address it tonight:
   - outer thinning, 12 of 20 runs done;
   - halfway guidance with the embryo's sign, whose build check is running. I'll register and launch it when the
     check passes.

The answer ended by asking: should the next step be the trophectoderm/ICM identity layer?

---

## Since then (to 12 December, about 00:10)

- **The trophectoderm/ICM layer.** The user answered "Yes, draft it".
  - The design for all three stages is in `docs/trophectoderm_layer_design.md`.
  - Stage 1 was registered on 12 December at 00:04 as trophectoderm-layer-v1 (`docs/trophectoderm_layer_protocol.md`).
    It is a position-driven Hippo–YAP switch, plus FGF4 coming from the ICM only. Its runs wait for GPU memory.
- **Halfway guidance with the embryo's sign** (guided-sign-v1) was registered on 11 December at 23:32 and is running.
- **Codex's te-icm-compaction-sign-v1.** It applied the embryo's sign from compaction, guided only the 8→16 division,
  and stopped at 32 cells. Halfway guidance gave 4–7 inner cells at 32 cells, and full guidance reached 8 in 2 of 5
  histories. I recounted these numbers from its run files.
- **Outer thinning** (outer-thinning-v1) is still running, 15 of 20 runs done.

---

## Corrections after Codex's comments (12 December)

I checked Codex's three revisions against the run records, and all three hold.

1. **Cavity → fate and timing.** Slowing cavity growth early can change labels.
   - In cavity-growth-rescue-v1 the pump was halved between t = 9.125 and 20. In history 1313 this turned 10 of 128
     cells from NANOG-high to GATA6-high. The other four histories had no change.
   - Codex's dense replay (cavity-growth-dense-replay-v1) fed the control's ligand to the slow run. All ten cells
     went back, and the replay reproduced the control's labels.
   - So shape reaches identity in a sensitive window, through the ligand.
   - The direction is still the dilution sign: less lumen growth gave more GATA6. That is opposite to Ryan et al.
     2019, where reduced lumen expansion lowered primitive endoderm and luminal FGF4 partly rescued it.
   - The answer's "after that nothing the cavity does changes a label" holds only for changes made after 64 cells
     (lumen-sign-v1).
   - The useful next test is when and where cells receive ligand, not the average GATA6 level.
2. **Cell contacts.** "Geometry decides which cells, not how many" was wrong.
   - With native exchange, 5 of 10 histories ended unequal: 24:40, 30:34, 36:28, 27:37 and 28:36.
   - With the ligand well mixed (exchange ×100), every history ended 32:32.
   - So contact-dependent transport changes the proportions as well as which cells.
3. **Making inner cells.** Codex's two-wave studies, te-icm-two-wave-guidance-v2 and
   te-icm-two-wave-half-guidance-v1, used the embryo's sign from compaction on Codex's schedule at step 0.03125.
   They stopped at 32 cells, with no cavity. I recounted both from the run files.
   - Full guidance at both waves gave 9, 8, 9, 8 and 10 inner cells, so 8 or more in 5 of 5. 42 of the 44 were
     already inside at birth.
   - Halfway guidance at both waves gave 7, 7, 7, 6 and 5, so 0 of 5 reach 8.
   - Making inner cells and keeping them beside a one-sided cavity remain separate problems.
4. **Keeping inner cells (12 December, 00:40).** outer-thinning-v1 showed that the seal's retention came from its
   centre nudge, which moves exposed sealed cells towards the embryo centre by hand.
   - Without the nudge, the seal keeps 0–2 inner cells, as with no seal.
   - "Keeping inner cells: needs a late cavity or the imposed seal" should read: it needs a late cavity, or cells
     moved by hand.
