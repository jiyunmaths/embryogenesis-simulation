# Earlier pressure opening leaves separate pockets

**Neither history formed one persistent enclosed cavity at either timestep.** In history 1314 at coupling step 0.5, two slits were open together from t=18.045 to 18.085. They joined separate pairs. At step 0.25 only one slit qualified at a time. No run ever joined three wet pockets in the same component. Across the four early-opening runs, the largest component at t=36 held 28.6–59.8% of the water, below the required 80% throughout t=31–36.

## Opening and transfer

| History | Coupling step | Opening rule enabled | First qualifying slit | Peak simultaneous slits | Longest measurable passage | Separate compartments at t=36 | Largest share at t=36 |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1314 | 0.50 | First wet pair, t=15.890 | 17.625 | 2 | 2.675 | 13 | 28.57% |
| 1314 | 0.50 | t=18 | 18.025 | 1 | 2.580 | 13 | 28.58% |
| 1314 | 0.25 | First wet pair, t=15.655 | 18.243 | 1 | 7.153 | 14 | 44.53% |
| 1314 | 0.25 | t=18 | 18.415 | 1 | 6.978 | 14 | 44.53% |
| 1315 | 0.50 | First wet pair, t=14.705 | 18.000 | 1 | 0.500 | 5 | 59.80% |
| 1315 | 0.50 | t=18 | 18.160 | 1 | 0.840 | 5 | 59.80% |
| 1315 | 0.25 | First wet pair, t=15.930 | — | 0 | — | 4 | 46.78% |
| 1315 | 0.25 | t=18 | — | 0 | — | 4 | 46.78% |

A slit qualified once both adjacent pockets were wet, its width reached 0.002 embryo radii, its area reached 10⁻⁶ squared embryo radii and its boundary clearance reached 0.01 radii. Measurable passages also required at least 0.25 model time units and 10⁻⁵ normalized water units of gross transfer. Overlap comes from all hydraulic substeps. The water-share plot samples the coupling clock. Early spikes in share can occur when only the first pocket is wet.

In history 1314, the 0.5 run gained 0.375 model units of qualifying opening before t=18, with 1.37×10⁻⁴ normalized water units of gross transfer. The opening in the same dominant pair on both clocks lasted 2.675 and 7.153 model units. Its transfer and dwell therefore remained sensitive to the numerical clock. At the finer clock the first resolved opening still advanced by 0.1725 units relative to the delayed arm. In history 1315, early activation advanced the single resolved opening on the 0.5 clock by 0.16 units and shortened it from 0.84 to 0.50 units. No passage qualified on the finer clock. The largest share ever held by a leading group of two or more linked wet pockets in any early-opening run was 15.0%.

Timing shifted local openings with very little effect on the compartment-scale outcome. The endpoint compartment counts agreed in all four matched comparisons, and moving activation earlier changed the final leading share by at most 0.009 percentage points. The two branches of history 1315 had exterior crossings on both clocks. Neither early branch of history 1314 had any exterior crossing. There were no reported neck storage or containment failures. Earlier eligibility alone did not sustain a multi-pocket drainage path with these wall and pumping parameters.

## Coupled and numerical checks

Both timing arms started from dry zygotes in each history. Ligand dynamics, cell identity, cell motion, junction stress, pumping and fluid feedback remained active. The cap-angle transition from 45° to 35° stayed at t=18 for both arms. Hydraulic steps of 0.005 and 0.0025 were used from the first contact graph in both arms. The paired delayed runs are the timing controls. The earlier delayed study used larger hydraulic steps before t=18 and differed by up to 0.113 percentage points in endpoint share. The 0.5 and 0.25 coupling steps also use Radau and BDF for chemistry respectively, and 256 and 512 local slit intervals. Thus the agreement on cavity failure spans two numerical configurations. The timing-sensitive slit details do not establish independent convergence of each discretization.

Matched runs agreed before the first wet pair within 2×10⁻¹² for saved marker, fluid and geometry readouts. The reconstructed edge intervals reproduced the overlap durations and largest connected group. Maximum errors were 9.8×10⁻¹⁵ in the combined water and solute balance, 1.4×10⁻¹⁷ in shared storage reconstruction and 4.9×10⁻¹² in ligand amount. All 256 endpoint labels agreed across the four timing pairs. In each pair the same three tracked inner families retained the resolved maternal profile in both daughters through t=36. The final whole-tissue axis ratio changed by less than 0.001 in every timing pair.

[Protocol](protocol.md) · [Verified summary](summary.json) · [Hydraulic checks on saved contacts](frozen_checks.json) · [Trajectory figure](slit_timing.png)
