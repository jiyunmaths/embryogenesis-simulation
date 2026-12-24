# Cavitation from three independently divided zygotes

The model produced microlumens before the last division in all three core-demand histories. One history had a temporary merger between two enclosed pockets. No tested condition produced a persistent, enclosed cavity holding 80% or more of the added water over the final ten time units. Both timesteps gave the same verdict across all 30 history-by-condition pairs.

## Formation and controls

Each history (1311–1313) started with one cell and zero added water. The volume-constrained 3D power-cell model supplied moving contact faces through the 64-cell stage at model time 15. The post-cleavage cavity calculation continued on those final faces to time 120. Depletion weakens contacts through the assumed adhesion law. Osmolyte pumping and the resulting water flux drive inflation. The primary core-demand condition concentrates uptake within the inner half-radius and uses the previously identified, near-yield annular load. Uniform demand left the contacts closed at the same supply and total demand. Switching off depletion-sensitive adhesion also left the contacts closed. Switching off pumping gave the same opening times as the primary arm, but the contacts stayed dry.

| History | First filled pocket at fine timestep (time, cells) | Primary enclosed merger | Fluid compartments at t=120 | Largest share at t=120 |
| --- | --- | --- | ---: | ---: |
| 1311 | 14.08, 60 | One temporary pair | 3 | 43.62% |
| 1312 | 14.14, 60 | None | 3 | 42.72% |
| 1313 | 13.10, 56 | None | 3 | 45.57% |

The primary trajectory had 25–31 inflated pockets at peak at the fine clock, and three separate pockets remained. The added fluid stabilized near 0.865% of the original embryo volume. No inflated primary pocket crossed the outer boundary at saved observations. No primary-arm added water was lost at division remaps.

## Conditions that increased fluid volume

- The near-closed slit still left three compartments in each core-demand history, with final largest shares of 35.7–45.3%. This is the qualifier on fast exchange. The slit arm transfers the earlier conductance *multiplier* to the exploratory fast-exchange law.
- Allowing 3% free swelling gave seven to nine surviving components, holding a total of about 3.06% of the embryo volume. The largest held 12.4–20.0% of added fluid. There were enclosed connections, but the faster repeated opening and closing of apertures was timestep dependent.
- Removing the envelope load let fluid either stretch across several contacts or grow outward. All three unconstrained histories crossed the outer boundary. Permissive imposed opening at time 6 also inflated exposed contacts in all three histories.
- Disabling pressure pooling on merger was tested on the permissive background. That background had no scored fast-exchange merger, so this control cannot isolate the contribution of pooling in the core-demand history that joined.

## Verification and interpretation

Both timesteps identified the same primary contact pair joining at t=16.40 in 1311. Independent 3D voxelization at three spatial resolutions found two components at t=16 and one at t=16.40, with the lenses at least 0.319 embryo radii inside the outer hull. At the first recorded join they held about 0.011% of the original embryo volume combined. They remained joined at t=17.5 at both clocks and had separated again by t=18.0 at the finer clock and t=18.5 at the coarser clock. The final primary shares differed by at most 0.29 percentage points. Strict endpoint-count and boundary-count agreement held in 21/30 comparisons. Event-presence and final dominance verdicts agreed in all 30. Repeated join counts and the detailed unconfined shapes are sensitive to timestep, so they provide no estimate of biological merger rates. Maximum water and solute balance residuals across all 60 runs were 9.8×10⁻¹³ and 3.2×10⁻¹² in model units. [Two-pocket replay and voxel audit](merger_audit.json)

The experiment supports a conditional sequence in the model from concentrated demand, to loss of adhesion, to osmotic water entry, to occasional pocket contact. The three independent geometries support the opening result in that regime. Sustained formation of one dominant cavity remains unresolved. The fluid volumes evolve on simplified double-cap surfaces. Aperture formation pools pressure through a discrete rule, and post-cleavage packing, the outer shell and the depletion profile do not respond to water. The result is a test of the equations and assumptions at the declared settings, without fitting or using embryo images.

[Protocol](protocol.md) · [Per-run scores](scores.csv) · [Paired numerical checks](verification.json) · [Trajectory figure](zygote_cavity_merger.png)
