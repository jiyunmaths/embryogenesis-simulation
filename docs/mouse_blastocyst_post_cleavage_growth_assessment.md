# Growth and relaxation after the first wet cleavage

**Mechanical relaxation creates exterior faces even when cavity water is fixed.** This result holds at both timesteps for daughters of the same inner mother in history 1314. Continued filling affects the face areas and the timing of exposure. The size and the identity of the first exposed sister are sensitive to the timestep. [Protocol](mouse_blastocyst_post_cleavage_growth_protocol.md)

## First exposure by stage

All arms start at time 9.5 with the same 2.505696 pL cavity. Native cleavage exposes daughters `101110` and `101111` immediately, with exterior faces of 18.74 and 21.16 µm² respectively. At the cut the faces are identical between filling and hold arms, before the water intervention. The local rule leaves both daughters fully covered at the cut. The table gives the first face above the solver's anatomical threshold in each local arm. The time is the end of the indicated update interval.

| Timestep | Arm | `101110` first exposure | `101111` first exposure |
|---:|---|---|---|
| 0.0625 | Full filling | Relaxation at 9.5625, 3.594 µm² | Relaxation at 9.625, 7.709 µm² |
| 0.0625 | Volume hold | Relaxation at 9.5625, 3.294 µm² | Growth refit after pumping resumes, at 9.8125, 0.0176 µm². Relaxation in that interval increases it to 5.778 µm² |
| 0.03125 | Full filling | Relaxation at 9.625, 0.139 µm² | Relaxation at 9.5625, 0.0103 µm² |
| 0.03125 | Volume hold | Relaxation at 9.59375, 0.00527 µm² | Relaxation at 9.59375, 0.0639 µm² |

During the hold the exterior face of `101110` exceeds 1 µm² only at the coarse timestep. At the finer step its face stays below 0.1 µm² throughout the hold. For `101111`, the finer held run first passes 0.1 µm² at relaxation in the interval ending at 9.625. The first face above 1 µm² occurs after resumed pumping at both held timesteps, in an interval ending at 9.8125 and at about 4.238 pL. The full-fill arms reach about 8.050 pL by the end of the hold window at 9.75. The first appearance of an exterior face at fixed volume is reproducible. The face size and the threshold at which coverage is scored affect the biological interpretation.

The first growth fit under full filling briefly places part of the cavity on the exterior in both local arms. Native correction removes that cavity face, with both daughters still covered through the corrected fit. At the first daughter exposure in either held arm, the cavity is enclosed and there is no enclosure correction. These comparisons isolate mechanical relaxation as a route to surface exposure after a successful local split. The force term responsible for that motion remains unresolved.

## Original inner families and numerical checks

At the endpoint, original dry-cohort coverage in the 0.0625 local arms is six of 11 descendants in both filling and hold arms, and four of eight families stay covered throughout. At 0.03125 all four arms end with five of 11 original descendants inside. Endpoint cavities differ in size after the temporary hold, at about 37.16 pL in the held arms and 42.70 pL in the full-fill arms. These are same-age endpoint counts. The short hold offers no consistent gain in original inner-cell retention through the next cut.

The eight runs pass water, ligand, fitted-volume and sampled containment checks. Both held arms at both timesteps retain the same explicit cavity throughout the hold, with drift below 5 × 10⁻¹⁵ pL and no new lenses. The proposed relaxation rate is fixed. During the hold window, the local arms propose 0.025 at both growth rates. Backtracking accepts 0.02031 with filling and 0.00724 at fixed volume at the coarse step, and 0.02266 and 0.00904 at the finer step. The area differences can reflect both cavity geometry and the motion accepted by the line search. Both fill variants reproduce the archived labels, coverage and cut masks at each timestep. The coarse local hold logs a SciPy BDF arithmetic warning and reaches the endpoint with the numerical gates passing. The stage scorer verifies the checkpoint, native continuations, ancestry, plateau, coverage and chronological first faces. Raw results are in `mouse-blastocyst-post-cleavage-growth-v1` on the project data drive. [Independent scorer](../benchmarks/mouse_blastocyst_post_cleavage_growth_score.py)
