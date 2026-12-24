# Priority 3 · Can a localized zygote cue survive mixing?

Record the design before scoring the finite-mixing arms. Repeat the two polar and two in-plane placements of the original three-dimensional Gaussian and the same amplitudes, 0.05 and 0.5. Use the four registered 120³ Part B geometries. Each pair of timesteps tests one deterministic orientation. Start the cue at model time zero, conserve total N, and stop changing the spatial field at the first completed division. All later chemistry, cell volumes, contacts and divisions use the original equations and native geometry.

Let the material coordinate $u$ be the fraction of zygote occupancy to the negative side of an axial slice, so $0\leq u\leq 1$. Initialize the slice concentration excess $c(u,0)$ by integrating the mass-balanced Gaussian in the 3D zygote. Before first cleavage, allow local mixing between nearby slices,

$$
\partial_t c=D_m\partial_{uu}c,\qquad
\partial_uc(0,t)=\partial_uc(1,t)=0.
$$

The zygote's mean N, G and ligand continue to evolve. At abscission integrate the diffused excess against each daughter's actual occupancy fraction on the same cumulative-volume coordinate. Axial material order is assumed; there is no prescribed recipient. This is a one-dimensional model of intracellular mixing within a 3D developmental experiment. The transport coefficient has units of squared material coordinate per model time and is uncalibrated.

**Mixing conditions.** Set $D_m=m\log(2)/(3\pi^2)$, with $m=0,0.25,1,2,4,6,8,10,12$, plus complete mixing and a shared zero-cue control. Here $m$ counts half-lives of the slowest spatial mode in three model time units. Integrate to the recorded birth time in each run. Higher spatial modes mix faster. Report the residual imbalance as a percentage of the mean daughter's N and as a fraction of that patch's no-mixing imbalance. Use the full signed dose from the projection for every arm.

**Readouts.** At last cleavage and t = 24 score all 32 matched descendants, including intermediates, under the Part B classifier. Report direct N-high↔G-high switches, whether all profiles follow the receiving lineage, and changes from the zero-cue map. Report the strongest tested mixing rate retaining full lineage control and the adjacent failing rate, with any nonmonotonicity visible. Before each developmental replay, save a forecast: opposite inherited doses both at least 0.00216 predict full reversal at cleavage; both at least 0.0001 predict full reversal at t = 24. These are sufficient-dose forecasts from previous experiments. Leave smaller doses open. Test the in-plane placements against zero.

**Checks.** Require no-mixing projected doses to agree with the previous spatial experiment within 1e-8 of mean daughter N, positive daughter amounts, mass residual below 1e-12 of starting N, and repeated first-birth time and fraction within one mechanical step and 1e-6. Evaluate the Neumann cosine solution with 32 and 64 modes and independently with a 2048-bin finite-volume heat operator; require projected doses within 1e-8 and 1e-6, respectively, for every finite positive mixing rate. Compare unmixed and fully mixed endpoint concentrations and labels to the previous spatial and zero controls (maximum absolute log error 1e-5). Report both clock comparisons at the available anchors.
