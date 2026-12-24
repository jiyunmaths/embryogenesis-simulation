# What starts the zero-cue pattern?

In the first three completed 120³ Part B trajectories, restoring differences in how cell volumes change **between** divisions reproduced the N-high or G-high profile of every one of the 32 descendants at t = 24. Restoring only the measured daughter fractions at birth left every cell intermediate. These are two orientations of the same deterministic setup, with the aligned orientation tested at two timesteps. [Prospective interventions and scoring](entry_cue_origin_protocol.md)

| CPU replay | N-high / G-high / intermediate at t = 24, in each trajectory |
|---|---|
| Matched volume histories, half transferred to each daughter, measured contacts | 0 / 0 / 32 |
| Measured birth fractions only | 0 / 0 / 32 |
| Measured volume changes between divisions only | 16 / 16 / 0 |
| Both measured factors restored | 16 / 16 / 0 |
| Native volumes and births, equal pair conductances | 16 / 16 / 0 |

All three patterned interventions reproduced the native zero-cue map at 32/32 lineage addresses in each trajectory. With matched volumes and half transfers the native contact networks produced zero measurable intercellular spread throughout development. With native volumes, equalizing the conductance of every cell pair preserved the terminal map, while changing the sizes of the concentration differences. Each intervention kept the total tissue volume, synchronous birth times and full ligand kinetics. The homogeneous graph conserved total pair conductance.

At birth the transfer divides chemical amounts and volume in the same proportions. Proportional partition preserves concentrations. Between divisions cells can change volume at different rates. For intracellular N amount $A_i$ in volume $V_i$, the concentration $N_i=A_i/V_i$ changes through both chemical reactions and dilution,

$$
\frac{dN_i}{dt}=\frac{1}{V_i}\frac{dA_i}{dt}-N_i\frac{d\log V_i}{dt}.
$$

Changing volume also changes the secretion and uptake capacities per unit volume. This intervention identifies the measured volume histories as a sufficient input to the regulatory equations. It leaves open which mechanical force or numerical feature produced those histories, and how much of their effect passes through dilution versus ligand production and uptake.

**When the first differences appeared.** The native replay first crossed the 0.00001 log-range threshold one mechanical step after the 8→16 birth wave on both aligned clocks (t = 11.79375 and 11.79176). In the rotated fine run the first population crossing was at t = 9.78328, during the eight-cell interval; the first sister pair crossed at t = 10.73555. These times describe threshold crossings, not an exact onset of asymmetry. Both exact native replay and the reconstruction with both factors restored reproduced the GPU zero-cue labels at both anchors. Across the three cases, the largest anchor log errors were below 0.00000002 and 0.00000485, respectively. [Aligned fine replay](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-origin-v1/aligned_fine/origin.json) · [Aligned refined replay](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-origin-v1/aligned_refined/origin.json) · [Rotated fine replay](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-origin-v1/oblique_fine/origin.json)

**Amplification on matched volumes.** The exact-uniform control stayed uniform. With a single conservative N redistribution at first cleavage, reversing a 0.0001 cue switched 32/32 descendants at t = 24; reversing 0.000001 switched 24/32. All 32 profiles were intermediate at last cleavage for both of these doses. All three completed cases gave the same counts. The equations can amplify a small supplied asymmetry even after the measured source of zero-cue differentiation is removed.

An additional accounting check traced the two cells defining the first resolved gap. In the aligned fine run the N log gap reached 0.00004279 in the first step after the 16-cell wave. Differential volume change contributed +0.00004280 and differential change in N amount contributed −0.000000017. Halving the timestep gave the same ordering. In the rotated fine run the first resolved G gap reached 0.00001000. It began the eight-cell interval at 0.00000416, then differential G amount contributed +0.00000645 and relative volume change contributed −0.00000061. The immediate dilution explanation holds for the aligned crossing; the rotated crossing already includes accumulated chemical dynamics. [Accounting calculation](../benchmarks/stage_response/entry_cue_volume_accounting.py)

## A localized input before first cleavage

The aligned fine, aligned refined and rotated fine spatial replays gave the following outcomes. Each comparison uses the same 32 five-bit addresses. A positive polar dose favors the daughter on that side of the cleavage plane. All nine arms agreed at every address across the two aligned clocks at both scoring times.

| Initial patch | Inherited N excess as a fraction of mean daughter N | At last cleavage | At t = 24 |
|---|---:|---|---|
| Opposite poles, weaker Gaussian | ±0.00216 (±0.216%) | 32/32 switch | 32/32 switch |
| Opposite poles, stronger Gaussian | ±0.0216 (±2.16%) | 32/32 switch | 32/32 switch |
| Opposite points in the cleavage plane, either amplitude | Absolute fraction below 0.000000001 | Every label matches zero cue | Every label matches zero cue |

Every descendant of the daughter inheriting excess N scored N-high under the polar cues. The opposite first lineage scored G-high. The dose-based forecasts correctly predicted the full polar reversals at t = 24 and the stronger polar reversals at cleavage. The weaker polar result at cleavage was open before replay. The earlier first-daughter ladder had given 16 direct switches at 0.001 and 32 at 0.01. An effective dose of about 0.00216 now gives all 32 on the three completed trajectories. The replay treated the very small measured in-plane transfers as inputs and retained their signs. [Aligned refined spatial outcomes](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-origin-v1/aligned_refined/spatial.json)

The cue was encoded at t = 0 as a single mass-balanced spatial excess. Its projection used the two daughter occupancy fields measured at the actual split. The repeated first-division times matched the source exactly on both fine geometries. The projected birth fractions matched within 0.00000000002. The key assumption is that the excess survives to cleavage without intracellular mixing and preserves axial material order. The intracellular reactions use the zygote's mean state during that interval. This tests the sufficiency of a retained spatial asymmetry. It leaves open whether a transient perturbation would survive real mixing, and whether the resulting descendants keep their profiles in a new environment. [Aligned spatial outcomes](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-origin-v1/aligned_fine/spatial.json) · [Rotated spatial outcomes](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-origin-v1/oblique_fine/spatial.json)

The [live comparison](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-origin-v1/overview.json) records the available cases, numerical control checks, forecast outcomes and comparisons to the zero-cue map. It incorporates the remaining cases when the corresponding Part B data are complete. [CPU replay](../benchmarks/stage_response/entry_cue_origin.py) · [Spatial transfer](../benchmarks/stage_response/entry_cue_zygote_projection.py)

An independent adaptive BDF calculation on the aligned fine geometry checked the zero-cue intervention with between-division volume changes alone and the weaker positive polar patch. It agreed with every descendant label at cleavage and t = 24 in both cases. The largest absolute log-concentration discrepancies across the two anchors were 0.000000268 and 0.0000000272, respectively. The spatial check applied the projected excess directly in amount units. [Independent solver check](../benchmarks/stage_response/entry_cue_origin_bdf.py)
