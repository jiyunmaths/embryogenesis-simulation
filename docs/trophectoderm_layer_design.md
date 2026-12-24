# Trophectoderm/ICM identity layer: design draft

Drafted 11–12 December 2026 at the user's request ("Yes, draft it"). This page proposes the layer, how it couples to
shape and signalling, and the order in which to test it. The first stage is built and registered as
trophectoderm-layer-v1 (`docs/trophectoderm_layer_protocol.md`). Codex's `te_icm_*` studies are separate; this layer
reuses only their YAP time constants.

## Why the model needs it

- **It has no inside/outside identity.**
  - Inner cells are a NANOG/GATA6 mix, and cells lining the cavity behave like outer cells.
  - In the embryo, position sets the first decision. Outer cells become trophectoderm (TE) and inner cells the inner
    cell mass (ICM). EPI/PrE is decided only inside the ICM.
- **Identity is scored on the wrong cells.** The frozen reference runs NANOG/GATA6 in all 64 cells and is scored on
  all-cell fractions. Saiz et al. count EPI and PrE among ICM cells only.
- **Shape and identity never meet through the right link.** In the embryo, TE and ICM differ in what they do:
  - TE pumps fluid and seals its junctions;
  - the ICM is the FGF4 source;
  - the ICM sits on one side of the cavity.

  The model has polarity and exposure, but no identity that carries these roles.

## The layer (equation-driven, no imposed labels)

Each cell carries three variables, inherited unchanged by both daughters at division:

| variable | stands for | meaning |
|---|---|---|
| y | nuclear YAP | Hippo off in polarised cells, on in apolar ones |
| u | TE programme | CDX2, GATA3 |
| v | ICM programme | SOX2, OCT4 |

From compaction (t = 4.5; before it y = 1 and u = v = 0), with p the cell's own polarity:

    dy/dt = (p − y) / τ_y
    du/dt = (A(y) · R(v) − u) / τ
    dv/dt = (A(1 − y) · R(u) − v) / τ
    A(x) = x² / (x² + h²),   R(x) = 1 / (1 + (x / r)²)

- **Constants.** τ_y = 0.5 and τ = 1.5 are Codex's readout constants (te-icm-readout-v1). h = 0.5 and r = 0.2 are model
  choices, not fitted.
- **What the constants do.** With r = 0.2 the two programmes repress each other strongly enough to be bistable at
  intermediate YAP. A cell keeps its programme while its polarity is ambiguous, and switches only when polarity
  clearly changes.
- **Classes.** A cell is TE when u > 0.4 and u > v, ICM when v > 0.4 and v > u, and unresolved otherwise. The steady
  states are u ≈ 0.8 when fully polar and v ≈ 0.8 when fully apolar.
- **What decides identity.** Nothing assigns identity. Position decides exposure; the model's polarity law turns
  exposure into polarity; YAP follows polarity; and the switch follows YAP.

The biology behind each term, from memory and not re-read for this draft:

- polar outer cells keep YAP nuclear and turn on Cdx2 through TEAD4 (Nishioka et al. 2009);
- Hippo is active in inner cells and SOX2 is repressed by YAP (Wicklow et al. 2014; Frum et al. 2019);
- CDX2 and OCT4 repress each other (Niwa et al. 2005);
- the apical domain is enough to make TE (Korotkevich et al. 2017).

The layer has **no permanent commitment**. In embryos, inner cells stay able to make TE until about the 32–64-cell
stage (Posfai et al. 2017; Suwińska et al. 2008, from memory). A time-limited commitment can be added once the timing
is checked.

## How it couples

**Stage 1: built and registered now (trophectoderm-layer-v1).**

- **Shape → identity.** The switch is driven only by the model's own positions and polarity. It is passive: with no
  coupling on, the run is the reference run exactly (tested).
- **Identity → signalling: FGF4 from the ICM.** Each cell's FGF4 secretion is multiplied by R(u), so TE cells stop
  secreting.
  - In embryos Fgf4 is an ICM gene: an OCT4/SOX2 target, made by the epiblast.
  - TE cells keep their receptors, so they still take FGF4 up.
  - This makes the EPI/PrE decision an ICM matter, read out on ICM cells only.

**Stage 2: identity → shape (next).** Keyed on the TE class instead of exposure:

- TE cells pump: the Na/K-ATPase sits in the TE.
- TE–TE junctions are sealed by tight junctions, with a higher opening threshold.
- The aim is to test whether the lumen then opens at TE–ICM contacts and keeps the ICM on one side.
- Earlier rules keyed on exposure or polarity never moved the cavity off-centre (inner-cluster-v1,
  seal-contractility-v1). Identity-keyed rules differ from them where identity lags position.

**Stage 3: recalibration (your decision).**

- Score identity on ICM cells against the Saiz calibration litters, which hold ICM counts.
- Refit what that requires, and make a new frozen reference.
- The current reference stays frozen until then, and Stages 1–2 do not edit it.

## What the layer should reproduce (targets, not fitted)

- **16-cell stage.** Inner cells lose YAP and turn on SOX2; outer cells are CDX2-high but variable.
- **32-cell stage.** About 10–12 inner cells, all ICM; outer cells all TE.
- **Order of decisions.** EPI/PrE resolves after TE/ICM, over the 32–100+ cell stages.
- **Plasticity.**
  - Cells that change position change identity until about 32–64 cells.
  - Cells exposed to the cavity are not exposed to the outside, so the polarity law does not make them TE. This is
    the right behaviour: the PrE faces the cavity.

## Open problems this layer does not solve

- **The ICM depends on shape.** The default model has only 2–5 inner cells at 32 cells and loses them to the early
  cavity. Stage 1 therefore also runs on the radial-division, late-cavity chassis (oriented-division-v1
  radial_polar-supply), which has 19–22 inner cells at 64 cells.
- **Fate timing.** The N/G network still settles about one stage early and in sync. Stage 1 measures how the ICM
  restriction changes this; it does not fix it.
