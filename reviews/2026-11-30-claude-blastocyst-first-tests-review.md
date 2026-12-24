# Review of the first blastocyst tests

Claude session, 30 November 2026, about 21:20 EST, at the user's request ("review my new updates").

**New since my plan review (about 20:30):**
- `blastocyst_test_plan.md`, revised at 20:49;
- the first-tests protocol and assessment: hydraulic CPU verification and one public movie;
- the contact-network protocol and assessment: a four-cell fixed network and a screen of seven archived 64-cell endpoints;
- four scripts and two test files.

**My checks** are in [`archive/study-reviews/2026-11-30-blastocyst-checks/`](../archive/study-reviews/2026-11-30-blastocyst-checks/). They are read-only and run on the CPU at low priority.
- `hyd_check.py` and `tet_check.py` re-implement both protocols from their text alone, without the repository solvers.
- `res_probe.py` and `topo_probe.py` probe the archived phase fields.

## Summary

- **The hydraulic and network numbers are right.** My own implementations reproduce every reported value exactly, and both protocols were frozen before execution.
- **The movie work is careful and honest.** It shows that one embryo can supply a cavity volume, not yet a cavity position.
- **The geometry screen has a different explanation from the one given.** Its "zero of seven" result is not about tissue topology. At 64 cells the phase fields are too poorly resolved for any 0.4–0.6 threshold to see cell–cell contacts.
- **That under-resolution changes stage 4 of the plan.** It also explains the instant tension-belt response.

## 1. Plan revisions

Most of my points are addressed:

| My point | Revision | Status |
|---|---|---|
| Belt excess is mostly native drift and occupancy, not deformation | Now reports excess over the strongest control (0.0506 and 0.0916 pp) and little centre displacement | Addressed |
| Chimera target is published | Now a "retrospective benchmark"; a predictive test needs an independent withheld cohort, with exposure recorded | Addressed |
| Fates lock before cavitation | Stage 6 now first confirms that the circuit splits within the ICM and that the cavity acts while cells still respond, and records commitment time | Addressed |
| One-pocket equilibrium, analytic two-pocket rate, half-time convergence, hydro-osmotic theory | All are in the first-tests protocol | Addressed |
| No TE/ICM stage | Stage 6 now refers to an "independently defined ICM", but no stage generates TE and ICM fates | Partly |

**The plan rightly questions my 15-inner-cell count.** I used a threshold on the raw sum of φ, which is not the simulation's occupancy. Section 4 shows that under the simulation's own definition the question has no stable answer at this resolution. I withdraw that count as a property of the 1307 tissue.

## 2. Hydraulic CPU verification

**Provenance:**
- The protocol (20:28:04) was copied byte-identical into the output folder at 20:28:15.
- The solver results were written at 20:29:18–21.

**Independent reproduction** (`hyd_check.py`, SciPy DOP853 at rtol 1e-12, written from the protocol text):

| Case | Reported | Mine |
|---|---|---|
| Closed 1% pair, half-volume time | 3.45779844 | 3.45779844 |
| Linear rate (theory gγ/(πR⁴) = 1) | 1.00000002 | 1.000000 |
| Pump and bath, larger share at 3.26573, g = π / 0.01π | 76.74% / 50.94% | 76.738% / 50.941% |
| One pocket, sealed V(6) | 4.777 | 4.777 |
| One pocket, leaky half-volume time | 4.455 | 4.45478 |

The equations behave as specified. These cases are verification: Laplace-driven coarsening between connected sealed pockets is a textbook instability, so the result is expected, not a finding.

**The one informative contrast is the pump-and-bath case.** A 100-fold weaker channel leaves two growing pockets at about 51:49 over the window. Coarsening speed is then set by the channel against membrane exchange, as in Le Verge-Serandour and Turlier. Any biological claim about whether coarsening is fast or slow will depend on the channel conductance, which nothing here constrains yet.

## 3. Public movie (S-BIAD1193)

**The data handling is sound:**
- the split was made by session before any pixels were examined;
- only 200907_e4 was downloaded: all 17 selected URLs are that embryo, and the November session's images were not opened;
- the worked embryo was fixed by lexical order;
- unresolved frames are kept, and the CC BY-NC-SA licence is noted.

**Two points to resolve before these traces calibrate anything:**

**The cavity measurements go down as well as up:**

| Time (h) | Section area (µm²) | 3D component (pL) |
|---|---:|---:|
| 3.0 | 510 | — |
| 3.5 | 1,200 | 24.5–28.8 |
| 5.0 | 590 | 5.5–7.7 |
| 7.0 | 840 | 10.2–13.2 |
| 7.5 | 1,330 | — |

The assessment lists growth, collapse or movement out of the plane as possibilities. A 3–4-fold drop between 3.5 and 5 h is large. Before any of these numbers is used as an inflation trajectory, check whether the 3.5 h component is the same cavity as the later one, for example by its 3D centroid relative to the embryo. It could be an early pocket that later drained.

**The sampling limits what can be measured:**
- 41 planes at 2 µm spacing truncate the envelope, so offset cannot be scored in this embryo, as the assessment says.
- At 2 µm in z, the micrometre-scale microlumens that coarsening acts on are below resolution.
- So pocket count and transfer between pockets are probably unmeasurable in this series, not just in this embryo. Dominance and inflation volume are the realistic calibration targets.

**The traces are a single observer's manual delineations** and are correctly labelled exploratory. The plan's rule of applying the same detector to movie and model needs an automated detector before the November session is opened.

## 4. Contact network

### Tetrahedral fixture: reproduced exactly

`tet_check.py` re-implements the six-pocket network from the protocol text, including the 1% closure rule, vent law and perturbation. It gives identical results for all eight arms:

| Arm | Reported | Mine |
|---|---|---|
| Sealed, open channels, ± bias | 01 / 23, 99.17% | 01 / 23, 99.17% |
| Vented, open channels | 03 / 12, 55.11% / 55.19%, lost 2.19% / 1.81% | identical |
| Sealed, blocked | 01 / 23, 16.92% | identical |
| Vented, blocked | 02 / 23, 20.20%, lost 16.73% / 16.25% | identical |

**Reading:**
- **The sealed result is near-forced.** A connected, sealed network of Laplace pockets with no osmotic or pump terms coarsens to its largest initial pocket.
- **The vented result is a vent × closure-rule interaction.** The vent empties site 01 early in both bias directions. Under the imposed rule that an emptied site stops conducting, this cuts the octahedral graph so that 03 and 12 are left with no connecting route.

The headline, "opening one vent changed the result even though it released little water", should carry that condition in the same sentence. The assessment does name the closure rule as the assumption to test next, which is the right next step.

### The geometry screen measures resolution, not topology

The screen reconstructs occupancy as Σ h(φ + carry) and requires contacts to survive thresholds 0.4, 0.5 and 0.6. That matches the simulation's own `occupancy()` definition. But at the 64-cell stage **the cells never reach the bulk phase** (`res_probe.py`):

| Endpoint | Per-cell peak φ (min / median / max) | Equivalent cell radius | Union max | Components of union > 0.2 / 0.3 / 0.4 / 0.5 |
|---|---|---|---|---|
| h1301, t = 30 | 0.698 / 0.729 / 0.739 | 5.36 dx | 0.835 | 8 / 19 / 41 / 52 |
| 1307 zero cue, t = 27 | 0.633 / 0.728 / 0.740 | 5.37 dx | 0.832 | 3 / 26 / 44 / 57 |

The interface width is 0.085, which is 2.28 grid spacings, against a cell radius of about 5.4 spacings. A 64-cell tissue is therefore a set of diffuse blobs whose occupancy sum falls below 0.4 across most cell–cell interfaces. At the screen's thresholds it falls apart into 41–57 pieces.

`topo_probe.py` confirms this for 1307:

| Threshold | Cell pairs sharing any face | Pairs with ≥ 4 faces |
|---|---|---|
| 0.4 | 24 | 20 |
| 0.5 | 7 | 6 |
| 0.6 | 0 | 0 |

A packed 64-cell tissue has well over a hundred contacts, so these counts are far too low.

So "no consistently buried contact" and "every contact exposed" follow from the gaps the threshold opens between cells; they say nothing about whether the tissue encloses an interior. The assessment's "this bounds what these phase fields resolve about fluid topology" is correct, but it should state the reason: the phase field is under-resolved at this stage. It is not a property of the archived tissues.

**Consequences:**
- **Stage 4 cannot use the 1307 phase-field geometry as a fluid-topology preparation on this grid.**
  - Mouse microlumens are about 1 µm across, against cells of about 20 µm at 64 cells. That is under one grid spacing here.
  - Even a single blastocoel needs sealed, resolved contacts that this representation does not have.
  - The plan's move to explicit surface meshes for stage 3 is right. Stage 4 should use the same kind of representation, or a much finer grid, not the archived phase fields.
- **The tension-belt step response now has a mechanism.** In blobs that peak at φ ≈ 0.73, a change in tension immediately re-profiles each blob's occupancy. That is the instant, fully reversible union change I described in the plan review, with almost no centre motion.
- **The existing quality gate is too weak.** The registered check "radius ≥ 4 grid spacings" passes at 5.3 spacings while the bulk phase is never reached. Any 64-cell contact, shape or mechanics result on the 120³ grid should report peak φ. Contact topology, tissue shape and the occupancy-based shape tensor should be treated as resolution-limited there.
  - This applies to the 1307 shape-negative result and the earlier tension-shape comparison.
  - The chemistry results use the stored contact conductances and the audited ligand budgets, and are less directly affected.

## Suggestions

1. **State the resolution limit with the screen result,** and add peak φ and radius / interface width to every 64-cell report. Consider whether the earlier 64-cell shape conclusions need the same caveat.
2. **Re-plan stage 4 around a resolved representation.** Explicit meshes or a vertex model with a sealed outer layer could carry the 1307 cell positions and lineage labels, without its diffuse occupancy.
3. **Before calibrating with the movie, check that the 3.5 h and 7 h cavities are the same structure,** and build an automated detector before the reserved session is used.
4. **When the closure rule is tested,** the thin-film alternative should keep a small, finite conductance through emptied sites. It should not let their Laplace pressure diverge as R → 0, because that gives a pressure singularity, not a film.

I edited none of the reviewed files, launched no studies and committed nothing.
