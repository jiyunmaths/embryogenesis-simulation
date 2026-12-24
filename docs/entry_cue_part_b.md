# Part B. Can one early cue select lineage profiles during synchronous development?

Start with one spherical zygote and the homogeneous N/G/ligand equilibrium. Test whether the unperturbed chemistry stays spatially uniform, and whether the same descendants exchange N-high and G-high profiles when the first-cleavage cue is reversed. The two questions have separate readouts.

## What changes from Part A

All mothers in a generation start their rings together, two model-time units after the previous birth wave. Each ring evolves under the existing progressive mechanics. The whole generation divides on the first mechanical step when every mother meets the original duration, neck, overlap and daughter-fraction criteria. Conservative transfers within that wave consume zero model time. A complete trajectory must have five common start times and five common birth times for 31 transfers. The cells experience no cycle jitter, chemical partition noise or later perturbations.

The first plane normal is the entry frame's first axis. Later planes use the longest-axis eigenspace of each mother's occupancy covariance and the existing 3% degeneracy tolerance. The preferred frame axis cycles through the three axes by generation. Project it into the eigenspace and normalize it. If its projected length is at most 0.25, try the next axis. The signed normal fixes which child has lineage suffix 0. A single frame is used for both cue directions. This preserves shape-directed cleavage while removing stochastic tie-breaking.

Run an axis-aligned frame and a rotated frame with first normal proportional to (1,2,3) and second axis proportional to (−2,1,0). Use the same two 120³ geometry clocks as Part A on the GTX 1080 Ti. Frames test sensitivity to the Cartesian grid and are deterministic preparations. All four cases start with the same initial sphere and fixed kinetics. Synchronous cleavage still allows differences in cell shape, realized volumes and contact environments.

## Perturbation and chemistry

On each GPU geometry, integrate all 15 arms together with full ligand dynamics and mechanical feedback off. After the first conservative birth, transfer a fraction ε of the mean daughter N amount between the daughters. The positive arm gives N to lineage 0 and the negative arm gives N to lineage 1. Use zero and both signs of 0.000001, 0.0001, 0.001, 0.01, 0.03, 0.1 and 0.3. Track the existing one- and two-substep regulatory paths. The primary path uses two substeps. There is no imposed equality or averaging of the control concentrations.

## What counts as an answer

- **Uniformity throughout development.** At every mechanical step, calculate the between-cell log-concentration range separately for N, G and ligand in the zero-cue arm. Include pre-wave and post-wave populations. Report the maximum for each species, the two anchor values and the marker counts. Operational uniformity requires every maximum to be at most 0.00001 in both clocks and frames. Different cells can retain the same marker label while exceeding this continuous tolerance.
- **Cue reversal.** Immediately after the last birth and at t = 24, match the 32 five-bit lineage addresses across cue directions. Use the Part A primary N/G classifier. Count direct N-high ↔ G-high reversals and give intermediate transitions separately. The prespecified main comparison is ε = 0.1, with the full ladder for the smallest tested complete reversal. Check receiving-lineage orientation, both clocks and the rotation. Marker dominance at an instant is the endpoint.
- **Numerical evidence.** Check positive amounts and GPU field quality throughout, conservation and connected daughters at births, and connectivity and boundary occupancy on recorded observations. Verify synchronization directly from the recorded events. Compare regulatory substeps (maximum log discrepancy 0.001 on observations and births). Independently replay all arms on the saved native geometry with fourth-order Runge–Kutta and compare both anchor maps and concentrations (0.00001 log tolerance). Report any clock, orientation or continuous discrepancies explicitly.

The case order is aligned fine, oblique fine, aligned refined, oblique refined. Each case saves progress, observations, wave times, periodic restart state, native geometry and per-address results under the data4 study directory. [Machine-readable registration](entry_cue_part_b_registration.json)
