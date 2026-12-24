# Can axial clipping make a stationary blastocoel appear to move inward?

A growing cavity with a fixed center showed at most **0.026 embryo radii of apparent inward movement** among scorable synthetic trajectories. The corresponding November measurements were **0.292–0.386 radii**. The scorer detected every imposed inward trajectory. In the early September embryo, the same cropping schedules preserved the direction of the measured shift. Together these results weaken axial clipping alone as an explanation for the November shifts under the tested image conditions. The whole-embryo center during November cavitation remains unobserved. [November assignment and coverage audit](blastocyst_november_continuity_assessment.md)

The synthetic control follows one pocket. Subsequent tracking found interrupted visibility in e1, a rank exchange in e2 and a switch in the measurable pocket in e4. The numerical clipping results apply to their single-pocket fixtures. Observed movement of the largest detected region also depends on which pocket is measurable. [November tracking assessment](blastocyst_same_pocket_hydraulics_assessment.md)

## Known stationary and moving cavities

We used one ellipsoidal synthetic embryo, three November onset-to-peak growth and clipping schedules, and nine orientations per schedule. In each pair the cavities had the same size at every time, and the same optical sections were removed. One center stayed fixed relative to the embryo. The other moved inward by 0.274–0.396 embryo radii, depending on orientation. Scoring used the original thresholded-cortex and enclosed-cavity measurements. It reselected the first measurable cavity and the largest measured cavity after clipping. A positive migration score required at least three ≥2 pL measurements, a ≥15 pL peak, an eccentricity decrease of at least 0.10, and a peak eccentricity between 0.15 and 0.55. The 27 settings are repeated tests of one geometry. [Protocol frozen before measurement](../archive/study-reviews/2026-12-02-cavity-clipping/protocol.md)

| Image condition | Stationary cavity scored as moving | Imposed movement detected | Stationary peak minus onset among evaluable settings |
|---|---:|---:|---:|
| Full reference | 0/27 | 27/27 | −0.0018 to +0.0009 |
| Primary paired cuts at whole 2 µm sections | 0/20 evaluable of 27 | 27/27 | −0.0261 to +0.0144 |
| Finer microscope starting positions, same 2 µm optical spacing | 0/20 evaluable of 27 | 27/27 | −0.0262 to +0.0153 |

All seven unevaluable stationary settings in the primary comparison pointed toward the removed lower planes. Clipping thus affected **which trajectories could be scored**. Sampling also mattered before clipping. Although the analytic lumen remained contained in all settings, the locked segmentation selected an earlier peak than the imposed maximum in 17/27 uncropped stationary settings. A thin wall around a peripheral cavity can cease to enclose a dark component on the sampled grid. The reported displacements retain the scorer's actual choice of onset and peak.

**How closely did the crops match November?** Matching required every frame's bottom-plane cortical area to fall within the larger of 350 µm² or 10% of its measured November value. Whole-section cuts met that requirement for 6 stationary and 9 moving trajectories, all on the e2 schedule. We therefore registered a supplemental test allowing the microscope starting position to vary in 0.25 µm increments while retaining 2 µm spacing between actual images. It matched all three schedules. Among the area-matched settings, **0/17 stationary** and **27/27 moving** passed. The primary sensitivity that selected the closest plane separately for each rendered image also gave zero stationary calls among 20 evaluable settings. [Supplemental protocol](../archive/study-reviews/2026-12-02-cavity-clipping/axial_phase_protocol.md) · [Scores by schedule and orientation](../archive/study-reviews/2026-12-02-cavity-clipping/results.json)

| November clipping schedule | Measured November change | Area-matched stationary settings, finer starting positions | Largest apparent inward change among those settings |
|---|---:|---:|---:|
| e1 | −0.292 | 6 | −0.007 |
| e2 | −0.381 | 6 | −0.026 |
| e4 | −0.386 | 5 | −0.015 |

The positive control establishes that the rule can still detect movement. It does not guarantee an accurate magnitude for every orientation. With finer microscope placement, positive-control measurements ranged from −0.385 to −0.131. Selection of later onsets or earlier peaks can shorten the measured interval. [Paired whole-section controls plotted by orientation](../archive/study-reviews/2026-12-02-cavity-clipping/clipping_controls.png)

## Cropping a fully imaged real embryo

The complete September series comprised ten early bursts from one embryo, 200909_e1. Four bursts had a measurable enclosed cavity. All four remained measurable under every time-varying November schedule, and all three schedules matched their bottom-area targets in all ten bursts. Relative to the full image, the measured inward change was attenuated by 0.003–0.025 radii.

| Applied lower-field cropping | Onset to peak change, embryo radii |
|---|---:|
| Full September images | −0.174 |
| November e1 schedule | −0.171 |
| November e2 schedule | −0.149 |
| November e4 schedule | −0.158 |

The full-image reference ran from 3.0 h to the volume peak at 4.0 h. Its largest cavity was 9.31 pL, below the registered 15 pL cutoff. These paired measurements test bias over early expansion. They supply no independent late-stage migration score. Holding each schedule's onset or peak crop constant also retained all four measurable frames. The strongest fixed crop (e2 peak) shifted individual-frame eccentricity by as much as +0.080 and changed the measured trajectory to −0.221. Both the depth and the timing of clipping matter. [Paired real-frame measurements](../archive/study-reviews/2026-12-02-cavity-clipping/results.json)

The synthetic tissue has a smooth, fixed envelope and idealized fluorescence. It omits intercellular texture, motion of the embryo envelope, and the recorded collapses. The real-image control covers one early embryo. A full-depth series spanning cavitation onset and a ≥15 pL peak would directly test migration relative to the entire embryo.

## Reproduction

The CPU study reran the original segmentation and scored each trajectory with the November continuity scorer. It checked the September TIFF hashes, reproduced uncropped September cavity volumes and eccentricities, verified containment of every analytic cavity, and confirmed exact agreement between block-averaged synthetic preprocessing and the raw detector entry point on reference stacks. An independent readback reconstructed every migration decision from the per-frame records. The six existing Stage 5 and September regression tests passed.

Run the following commands from the repository root with a new output path to reproduce the study.

```bash
PYTHONPATH=. python -m benchmarks.blastocyst_clipping_control --out /tmp/blastocyst-clipping-replay
PYTHONPATH=. python archive/study-reviews/2026-12-02-cavity-clipping/axial_phase.py --out /tmp/blastocyst-clipping-replay/axial_phase
python archive/study-reviews/2026-12-02-cavity-clipping/summarize.py --study /tmp/blastocyst-clipping-replay
```

[Primary runner](../benchmarks/blastocyst_clipping_control.py) · [Microscope-position sensitivity](../archive/study-reviews/2026-12-02-cavity-clipping/axial_phase.py) · [Per-frame outputs on the project data drive](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-clipping-control-v1)
