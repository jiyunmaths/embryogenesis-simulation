# Oriented divisions: protocol (oriented-division-v1)

Written 10 December 2026 before any outcome. Runner `benchmarks/oriented_division.py`, verifier
`reviews/2026-12-10-claude-oriented-division-verify.py`, tests `tests/test_oriented_division_study.py`.

## Question

polar-inheritance-v1 found that unequal polarity inheritance and apolar contractility make no inner
cell mass, and its division log pointed (post hoc) at the division axis: cells divide along their
long axis, which for a surface cell lies in the surface, so only 3–4 of the 32 cells are inside.
This study tests that reading directly. Does a radial bias on the division axis at the 8-to-16 and
16-to-32 rounds make an inner cell mass of about the embryo's size (10–12 of 32), does the mass
survive the cavity, and does the cavity then sit to one side of it?

## Change

The model takes the leading eigenvector of the dividing cell's second-moment matrix C. Here mothers
of the fourth and fifth rounds (address length 3 and 4) use the leading eigenvector of

    C / λmax + β r rᵀ

with r the unit vector from the embryo centre to the cell's centroid. β = 0 is the model; a cell
turns radial roughly when its radial-to-longest variance ratio exceeds 1 − β; β = 1000 is a radial
division. Later rounds use the model's rule. The model's own split routine is used, reading the
biased matrix, from a subclass in the runner; no model file is edited (another session's running
study has them hashed). A test shows β = 0 reproduces the model exactly and β = 1000 gives radial
cosines above 0.999.

The rule is imposed, not derived: it stands in for spindle capture by the apical domain. If it
works, a polarity-dependent version is the follow-up.

## Design

Frozen reference model, one-clock settings, histories 1311–1315, step 0.125, end 34.5, 64 cells,
controls only. Couplings on: moving cells, cavity as a pocket body, shell envelope, ligand
compartment, fates. GPU energy gradient on the GTX 1080 Ti, 4 workers, low priority.

| arm | β | polarity changes of polar-inheritance-v1 | clock |
|---|---|---|---|
| none | 0 | off | early (cavity opens at 32 cells) |
| tilt03 | 0.3 | off | early |
| tilt1 | 1.0 | off | early |
| radial | 1000 | off | early and supply (cavity opens late) |
| radial_polar | 1000 | inheritance on, apolar tension ratio 1.5 | early and supply |

35 runs. The β values were chosen without a pilot; I do not know the distribution of cell shapes,
so tilt03 and tilt1 may be nearly the same as none or radial.

## Measures

Inner cell = no face on the embryo surface. Inner counts at the last 16-cell step, at t = 9.125
(32 cells), 12.125, 18.625 (64 cells), 28.125 and the end; NANOG-high count at the end; fates of
the inner cells at the end (reported, not forecast); cavity opening time, water, depth and side
cosine; one-sided mass = at least 8 inner cells, side cosine ≤ −0.5, depth ≥ 0.15; the radial
cosine of every biased division before and after the bias. "In at least 4 of 5" throughout.

## Forecasts

| | statement | p |
|---|---|---|
| R1 | all 35 runs complete and clean | 0.35 |
| R2 | none equals the pump-capacity-v1 early control cell for cell at the end, 5 of 5 | 0.90 |
| R3 | radial (early): at least 8 inner cells at 32 cells | 0.75 |
| R4 | tilt03: at least 8 inner cells at 32 cells | 0.25 |
| R5 | tilt1: at least 8 inner cells at 32 cells | 0.60 |
| R6 | radial (early): at least 8 inner cells at 64 cells (t = 18.625) | 0.45 |
| R7 | radial (early): at least 8 inner cells at the end | 0.30 |
| R8 | radial_polar (early): at least 8 inner cells at the end | 0.35 |
| R9 | radial_polar (early) ends with more inner cells than radial (early) | 0.35 |
| R10 | radial (supply): at least 12 inner cells at the end | 0.45 |
| R11 | no arm–clock pair gives a one-sided inner mass | 0.65 |
| R12 | radial (early): NANOG-high at the end within 3 of none | 0.45 |
| R13 | radial (early): cavity opens by t = 12 in all five | 0.65 |
| R14 | radial (early): 17 or more inner cells at 32 cells (overshoot) | 0.40 |

Reasoning. Radial divisions should put a daughter inside (R3), possibly too many (R14: 8 from the
fourth round, more from the fifth). Whether they stay is the open question: equal cells in a fixed
envelope minimise cell–cell area by forming one layer, and the early cavity flattened every inner
cell in the two earlier studies (R6, R7 below one half). Apolar contractility helped little before
(R8, R9). I expect no off-centre cavity because nothing in the model ties the cavity site to the
inner group (R11). Radial divisions may fail the geometry fit (R1).

## Rules

One run of each job; failures kept; no rescue. Post hoc analysis labelled. Not blind: I have seen
polar-inheritance-v1, including its division log, and the none arm repeats known runs.
