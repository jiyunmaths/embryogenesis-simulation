# Guided division: protocol (guided-division-v1)

Drafted, built and registered 11 December 2026 before any outcome. Runner `benchmarks/guided_division.py`;
tests `tests/test_guided_division_study.py`; independent verifier
`reviews/2026-12-11-claude-guided-division-verify.py`, written before outcomes. The runs start after
seal-contractility-v1 releases the GPU.

## Question

Two of this week's findings point at the same missing rule.

- **Inner cells.** oriented-division-v1: the model's long-axis cleavage leaves both daughters on the
  surface, so only 2–4 cells are inside at 32 cells. An imposed radial axis gives 10–13.
- **Exposed low-YAP cells.** te-icm-guided-cleavage-v1 (Codex, 11 Dec): the long-axis plane splits a
  modelled apical patch almost evenly, so no exposed daughter has low nuclear YAP at 16 cells. Hirate
  et al. 2015 saw such cells in 14/25 embryos. Tilting the 8→16 axis towards the apical axis
  produced them in 30/40 (halfway) and 34/40 (fully) sister pairs.

This study asks: **does one rule — cleavage tilted towards the cell's own apical axis, with the
apical patch shared out between the daughters — give both the exposed low-YAP daughters at 16 cells
and an inner group of 8 or more at 32 cells?** It also asks what follows in the coupled embryo with
the cavity.

## Rule

This is Codex's guided cleavage, re-implemented in a runner subclass, with the geometry functions
copied from `benchmarks/te_icm_explicit_apical_patch.py` and credited. For an exposed mother in a
guided round:

- the apical axis is the area-weighted outward normal of her exterior faces;
- the model's cleavage axis is rotated halfway (strength 0.5) or fully (strength 1) towards it;
- the daughters are placed at the model's separation along the new axis, with the model's half-cell
  volume split (clipped to 0.485–0.515);
- the apical patch, the outermost half of the exterior area along the apical axis, is cut by the new
  plane, and each daughter's polarity is min(1, 2 × patch share × mother's polarity).

Inside mothers and other rounds keep the model's rule. Everything else is the frozen reference: no
surface-share inheritance and no apolar surface tension. Tests show:

- the run equals the reference until the first guided division;
- the tilt and patch inheritance are applied as specified;
- cell content and volume are conserved.

| arm | strength | guided rounds | seal | clock |
|---|---|---|---|---|
| g_half | 0.5 | 8→16 and 16→32 | no | early |
| g_full | 1 | 8→16 and 16→32 | no | early |
| g_half8 | 0.5 | 8→16 only (Codex's rule as run) | no | early |
| g_half_seal | 0.5 | 8→16 and 16→32 | yes (sealed-outer-layer-v1 rule) | early |

Comparison runs, pinned and not rerun, come from oriented-division-v1 with the same plain settings:

| comparison | inner cells at 32 cells | at the end |
|---|---|---|
| none-early (model axis) | 3, 4, 2, 3, 3 | 0 |
| radial-early (imposed radial axis) | 12, 10, 11, 13, 12 | 0 |

## Design and measures

Frozen reference, one-clock settings, early clock, histories 1311–1315, step 0.125, end 34.5, 64
cells, controls only, 20 runs. Couplings on: moving cells, cavity as a pocket body, shell envelope,
ligand compartment, fates. GPU energy gradient on the GTX 1080 Ti, 4 workers, low priority. Build
check: history 1316 at step 0.5, no outcome printed.

**Marker readout.** The YAP and CDX2 scores use the te-icm-readout-v1 equations: YAP 1 and CDX2 0
until t = 4.5; then dy/dt = (p − y)/0.5 and dc/dt = (y − c)/1.5, with each step's polarity held over
the step. They are computed after the run from the polarity and exposure recorded at every move, at
step 0.125.

**Primary pair event.** At a 16-cell sample, a daughter of a guided 8→16 division has been exposed
since birth and has YAP < 0.5, while her sister is exposed with YAP ≥ 0.5. The readout inputs up to
32 cells are saved, so the verifier recomputes this independently. At this step, brief low spells
under 0.125 units can be missed, so a "no" is weaker than a "yes". Codex used step 0.03125.

Inner cells are those with no surface face. "In at least 4 of 5" applies unless stated.

## Forecasts

| | statement | p |
|---|---|---|
| G1 | all 20 runs complete and clean | 0.15 |
| G2 | g_full: at least 8 inner cells at 32 cells | 0.65 |
| G3 | g_half: at least 8 inner cells at 32 cells | 0.30 |
| G4 | g_half8: at least 8 inner cells at 32 cells | 0.15 |
| G5 | g_half: at least one exposed low/high YAP pair at a 16-cell sample | 0.60 |
| G6 | g_full: the same | 0.65 |
| G7 | g_full: both targets in the same history (≥ 8 inner at 32 cells and a pair) | 0.45 |
| G8 | g_full: inner cells at 32 cells within 2 of radial-early | 0.40 |
| G9 | g_full: at most 2 inner cells at the end (the early cavity still removes them) | 0.80 |
| G10 | g_half_seal: at least 15 inner cells at the end | 0.35 |
| G11 | g_full: NANOG-high at the end within 3 of none-early | 0.60 |
| G12 | g_half_seal: one-sided inner mass | 0.10 |

**Reasoning.**

- **g_full and the radial rule.** Full alignment with the apical normal is close to the radial
  rule for outer cells, so g_full should supply an inner group (G2, G8). Codex found 38/40
  cap-deprived daughters still exposed at birth, so the inner daughter may need the next round to be
  buried.
- **g_half.** A halfway tilt buries fewer cells (G3). Guiding 8→16 alone does little for the count
  at 32 cells (G4).
- **The YAP pairs.** These should reproduce Codex's result, less some missed by the coarser step
  (G5, G6).
- **Downstream.** The early cavity removes inner cells unless they are sealed (G9). With the seal,
  the kept count depends on supply plus internalisation (G10). Fates have not followed division
  geometry (G11), and sealed masses lined the cavity (G12).

## Rules of the study

One run of each job; failures kept; no rescue; post hoc analysis labelled. Not blind: Codex's
results at 16 cells and my radial results are known. The tilt strength, the patch definition and the
area-to-polarity map are model choices, not fitted to spindle angles or imaging. The marker scores
are uncalibrated and are used only for the qualitative pair event.
