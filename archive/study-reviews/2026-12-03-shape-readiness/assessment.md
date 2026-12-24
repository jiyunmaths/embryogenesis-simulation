# Can we measure an early pocket and simulate a known opening?

3 December 2026. The two tests in the [protocol](protocol.md) had separate decisions. **The September stacks did not qualify for measuring both initial radius and full depth. The supported three-cell fixture passed its registered numerical tests.** Neither result identifies which junction opens in an embryo. No biological history was replayed, and no evaluation embryo was opened.

![Known-size recovery by embryo and orientation, opening and closing of a supported neck, and signed volume transfer under three pressure histories](readiness.png)

## 1. How much of an early pocket can the images resolve?

We reprocessed the first three sampled stacks in each of four previously examined September embryos (0, 0.5 and 1 hour in the archived series). The original images have 0.173 µm lateral pixels and 2.0 µm between optical sections. The unchanged whole-stack analysis found zero eligible pockets in all 12 stacks at all three segmentation thresholds. Only the three 200909_e1 stacks met the original axial-coverage criterion. The minimum object volume in this analysis is 250 µm³. The known-size test lenses span only 6.0–54.9 µm³, so zero eligible pockets cannot establish that the tissue lacked pockets at that scale. [Whole-stack results](early_stacks.json) and [original observation rule](../../../docs/blastocyst_september_screen_protocol.md)

To distinguish finding a dark region from measuring its shape, we inserted known lenses into unaltered tissue backgrounds. We gave the estimator each lens's lateral center and orientation. It still had to estimate axial center, radius, depth and contrast. The two true radii were 1.635 and 2.357 µm. Six radius–angle combinations spanned full depths of 1.35–4.71 µm. The primary pass required detection, correct size class, a radius error no larger than 0.35 µm and a full-depth error no larger than 0.50 µm in at least 90% of trials for every embryo and orientation. The blank allowance was 5%. The optical blur and 75% contrast are assumptions.

| Primary test, four embryos | Count | Fraction |
|---|---:|---:|
| Positive detection | 849/864 | 98.3% |
| Correct nearer radius class | 750/864 | 86.8% |
| Radius within 0.35 µm | 643/864 | 74.4% |
| Full depth within 0.50 µm | 450/864 | 52.1% |
| All criteria together | 413/864 | 47.8% |
| Positive call on a site with no lens added | 18/36 | 50.0% |

Each of the first four rows is scored on every injection. The embryos gave **58, 81, 138 and 136 joint passes out of 216 each** in the order shown in the figure. Only one of the twelve embryo–orientation groups passed 90%. Sharper and broader simulated axial blur gave 425/864 and 337/864 joint passes. All 72 noiseless reference cases passed. Forward templates changed by at most 0.22% in relative norm under the independent subpixel refinement check. Findings were scored from the saved individual trials. [Scores by embryo, angle and blur](image_score.json) and [image checks](image_qc.json)

The 864 injections are repeated trials within **four calibration embryos**. Lens orientation was assigned to a different tissue site in each stack, so orientation and local texture cannot be separated by comparing columns of the figure. The unaltered sites have no independent microscopic annotation. A positive call there measures background ambiguity, not a confirmed false detection of a natural pocket. The optical response has not been measured with beads and the injected lenses are symmetric. We cannot infer that every imaging method would fail. For these stacks and this method, selecting a starting radius or an embryo's first opening pair would exceed the evidence.

## 2. Can a supported three-cell contact move and conduct the right amount of water?

The test separates the **normal traction opening the neck** from the **pressure difference pushing water along it**. The test geometry has three supported cells around two finite fluid chambers, joined by a 2 µm long neck. Its elliptical cross-section has a fixed horizontal semiaxis of 1 µm and a variable full height. One overdamped normal wall coordinate determines the aperture. The independent solid-volume readout uses closed triangulated cell surfaces. The ends of the wet region and its lateral extent are fixed inside the surrounding solid. The exterior moves by construction to accommodate the water while preserving cell volume. Chamber entrances and reservoir viscous losses are omitted.

A pressure pulse from second 1 to 7 supplied 24 Pa normal traction. Adhesive closure, spring stiffness and drag were prescribed. The loaded wall reached a full aperture of **0.44998 µm**. It closed at second **7.83174**, compared with **7.83176** from the force equation. With an open neck and identical chamber pressures, it transferred zero water. A blocked wall under a pressure difference and a mobile wall under subthreshold normal load also transferred zero.

| Fine-resolution arm | Net transfer at 14 s, µm³ | Gross transfer, µm³ |
|---|---:|---:|
| Openable wall, positive pressure difference during load | +0.91652 | 0.92949 |
| Same wall, negative pressure difference | −0.91652 | 0.92949 |
| Pressure direction reversed at 4 s | −0.25250 | 1.03481 |
| Mechanically held open after the driving pressure was withdrawn | +0.76837 | 1.42717 |
| Blocked, below opening threshold, or open with zero pressure difference | 0 each | 0 each |

Gross transfer counts both directions. For example, the held-open chambers had exchanged a net 1.09777 µm³ at release. Their stored pressure difference then drove liquid back. For the wall that reclosed, the remaining imbalance persisted after closure. These are consequences of a specified synthetic pressure history, spring law and chamber compliance.

**Verification.** The three meshes and clocks used 4, 8 and 16 radial divisions in the flow cross-section and timesteps of 0.04, 0.02 and 0.01 s. At an independent 0.37 µm aperture the conductance error against elliptical Poiseuille flow fell from 3.76% to 0.96% to **0.243%**. Middle-to-fine gross transfer differed by less than 0.8% across nonzero arms. A second calculation integrated the analytic exchange law independently of the runner, read all 1,401 saved states per arm, and found a maximum signed-volume discrepancy of 0.213% of the corresponding reference gross transfer. Relative chamber-budget residual was at most 1.5 × 10⁻¹⁶. The worst individual cell volume error across seven surface readouts per fine arm was 0.0590%. All observed exterior boundaries stayed dry and a geometric bound left at least 1.94 µm of solid above and below the water over the saved trajectories. The mechanical work and fluid dissipation balance held within 4.3 × 10⁻¹⁵ relative to the work/dissipation scale. [All 28 registered runner checks and meshes](fixture.json) and [independent trajectory readback](verification.json)

This qualification covers a supported T junction with **one moving wall mode**. An unrestrained triple line, a growing contact rim, unmeasured embryo adhesion and fluid escape to the bath were outside the model. A closed exterior is imposed and verified for consistency. The reference does not test whether a living tissue forms that seal. It also does not test whether distributed fluid pressure selects and opens a path by itself.

## Decision and reproduction

Next, let individual wall and rim vertices move under load at a supported three-cell edge, retain finite reservoirs, and repeat the closure, signed-flow, cell-volume and containment checks on successive meshes. In parallel, seek early stacks with independently measured optics, finer axial sampling and the two competing pockets fully in frame. Repeat the known-size test before reading biological outcomes. Until then carry starting-size and angle ranges through sensitivity analyses. The history-1301 event and the 64-cell merger experiment remain gated. [Updated roadmap](../../../docs/blastocyst_shape_roadmap.md)

The [image](imaging_registration.json) and [mechanics](fixture_registration.json) registrations pin the common protocol and source files. The image archive hashes and OME spacings were checked when the stacks were opened. The two runs took approximately 37 and 66 seconds wall time respectively here, measured from their registrations to output. These timings do not estimate the cost of a free-boundary tissue model.

The full run is stored at `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-shape-readiness-v1/`. It contains the per-trial CSV and all seven fine trajectories. From the repository root, use a **new empty output directory** to repeat the experiment. The image runner also requires the archived September TIFFs in their recorded locations.

```bash
D=archive/study-reviews/2026-12-03-shape-readiness
S=$(mktemp -d)
cp "$D/protocol.md" "$S/"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
P=/home/sji/miniforge3/envs/deeplearning/bin/python
"$P" "$D/imaging.py" "$S"
"$P" "$D/fixture.py" "$S"
"$P" "$D/assess.py" "$S"
```
