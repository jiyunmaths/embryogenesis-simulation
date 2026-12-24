# What seeds the zero-cue pattern, and can a spatial zygote cue select a lineage?

Registered 26 November 2026 before scoring these interventions. Use the four 120³ Part B trajectories, the same two observation times and classifier, full ligand dynamics, and the existing non-feedback chemistry. The two orientations are deterministic preparations. Each is run at two timesteps. Report incomplete cases individually.

## Source of the zero-cue difference

On the CPU, replay each recorded geometry from the uniform zygote. Include an exact native replay as a positive numerical control. Keep the recorded time of every division, total tissue volume at every time and the measured conductances. Compare four settings:

| Setting | Volume fraction inherited at each birth | Relative changes in cell volume between births |
|---|---|---|
| Matched | One half per sister | Common to all cells |
| Birth only | Measured | Common to all cells |
| Between births only | One half per sister | Measured |
| Both | Measured | Measured |

Each mother transfers its chemicals, secretion capacity, uptake capacity and volume in the same fractions. Within each synchronous generation start with the transferred volumes. Multiply them by the individual measured fold changes since the wave (or a common factor) and normalize to the recorded total volume. This preserves inherited concentrations through a split, apart from a common rounding adjustment to total volume. Record both sides of each wave and the earliest native knot where any N, G or ligand between-cell log range exceeds 0.00001. Record the two extreme lineage addresses, the marker maps and continuous spreads. Compare the reconstructed-both and exact-native controls with the original zero-cue GPU maps at both times, requiring identical labels and maximum log error below 0.00001. Report any discrepancy. A volume intervention changes the effective dilution and secretion/uptake per volume together.

On matched volumes and half births, compare zero with first-daughter N perturbations of ±0.000001 and ±0.0001. Also replay the matched and exact-native zero controls with a complete exchange graph assigning each edge the mean measured pair conductance at that time (including missing edges). This preserves total conductance. These controls distinguish the ability to seed a split from the ability to amplify an input. Report separate sister-pair and population ranges.

## One localized input in the zygote

Introduce a three-dimensional Gaussian N excess at model time zero, centered 0.60 model length units from the zygote center with standard deviation 0.20. Subtract its occupancy-weighted mean from the field once, so total N is unchanged. Use amplitudes 0.05 and 0.5 relative to the initial mean N concentration, at either pole of the division axis and at opposite points in the cleavage plane. The ordinary intracellular circuit continues to act on the zygote mean. The spatial excess is a passive, conserved component up to first cleavage. After partitioning, all N participates in the original coupled circuit. This is a minimal retained spatial cue. Intracellular diffusion, local reaction of the excess and cytoplasmic flow are open extensions.

Measure ownership from both actual daughter occupancy fields at abscission on a repeat of the first division. Declare a kinematic assumption: material slices retain their order along the cleavage normal. Match initial and final slices by cumulative occupied mass. Integrate the initial spatial excess over the fractions inherited by each daughter. The assignment includes the diffuse interface and permits patch overlap. Record initial mass balance, the inferred signed transfer as a fraction of mean daughter N, first-birth time and daughter fractions. Require the repeat to agree with the Part B first-birth time to one mechanical step and fraction to 0.000001. The excess must sum to zero within 1e-12 of starting N and leave both daughters positive. No subsequent forcing or imposed child sign is allowed.

Before running downstream chemistry, calculate the inherited doses. Use the completed Part B dose ladder to predict each paired polar reversal: a magnitude at least 0.01 on both sides predicts 32 switches at both observations; a magnitude from 0.0001 up to 0.01 predicts 32 at t = 24 and leaves cleavage open. At other magnitudes report the result without interpolation. Score the in-plane arms against zero as orientation controls. Preserve the measured residual, including its sign. The 3D encoding and transfer are modeled choices, not calibrated fertilization mechanisms.
