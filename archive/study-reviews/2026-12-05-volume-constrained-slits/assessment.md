# Water-constrained native slit reconstruction

**The stronger fixed-contact supply sustained a dominant enclosed cavity at both timesteps after the slit budget constraint was enforced.** Both passed the t=43–48 extension with zero slit rejections and no exterior wet crossing. Minimum shares were 95.12% and 90.26%. Only the coarse run passed the original t=37–42 window.

## Cause and correction

The previous fixed-contact strong donor-supply runs requested native neck openings that could require more liquid than the adjacent pockets held. The native bookkeeping assigns half the filled neck volume to each pocket. Even when the smaller free lobe is reduced to zero, a large elastic opening can exceed that budget. The solver therefore rejected the slit and permanently blocked that edge. [Prior experiment](../2026-12-05-fixed-contact-donor-supply/assessment.md)

The revised rule first attempts the original nonlinear reconstruction. If the request is infeasible, it brackets a smaller opening that satisfies the existing water constraints, accepts that lift as the mechanical state, and leaves the slit eligible for future opening. The pocket inventories remain fixed during the projection. The native balance and the water charged into the added films remain in the full budget. The constraint changes the native mechanical update at the water-availability boundary. An active constraint is explicitly recorded, and a remaining failed reconstruction fails the numerical gate. [Protocol](protocol.md) · [Implementation](run.py)

This reruns the stronger donor-maintenance source with fixed t=18 contacts in history 1314. Pressures, film apertures, source fluxes and chemistry evolve. The source replenishes film export and concurrent ordinary water losses in active donors, and has unlimited cumulative inventory. The cavity gate requires the same enclosed pocket to hold at least 80% of all water at every hydraulic step from t=37 to 42 and the slit solver to pass.

## Original persistence window

The corrected coarse run held at least 95.06% in the same enclosed pocket throughout t=37–42 and finished at 95.12%. The corrected refined run finished at 89.65%, with a minimum of 72.23% in that window. It crossed 80% at t=39.015. Both passed reconstruction with zero native slit rejections, zero exterior wet crossings and a constant contact geometry. The original late-window result therefore qualifies at the coarse clock only.

The volume constraint activated nine times on the coarse clock and 503 times on the refined clock. The smallest accepted opening factor was 0.9918 and 0.9660, respectively. These interventions are recorded as water constraints on the mechanical state, rather than discarded candidate slits. They can alter later transport and cavity timing. Gross exchange through drained sites reached 14.385 and 8.991 pL by t=42, with 20.563 and 17.117 pL of external donor supply. The prescribed source remains unlimited in cumulative volume.

## Reconstruction audit

Eight saved failed requests, four from each timestep, were replayed independently on their matching t=18 contact geometry. The original opening failed the original reconstruction in all eight cases. The smaller accepted opening closed the volume balance in every case. Increasing the bisection depth from 12 to 20 changed the scaling factor by less than $2^{-12}$, free pocket volumes by at most $2.2\times10^{-7}$ model units, and slit storage by at most $4.4\times10^{-7}$. These are tests of the local feasibility projection. Global formation times remain dependent on the coupled timestep. [Audit results](summary.json) · [Replay code](audit.py)

## Extended persistence with the solver passing

| Corrected model | Coarse step 0.5 | Refined step 0.25 |
| --- | ---: | ---: |
| Minimum dominant share t=43–48 | 95.12% | 90.26% |
| Share at t=48 | 95.15% | 92.27% |
| Continuous dominance begins | t=27.0 | t=39.015 |
| Native slit rejections | 0 | 0 |
| Exterior wet crossings | 0 | 0 |
| Water constraints activated | 9 | 503 |
| External water supplied through t=48 | 26.74 pL | 24.77 pL |
| Gross exchange through drained sites | 18.83 pL | 15.31 pL |

The extensions reproduced every original developmental observation through t=42 exactly. In each extension the same winning pocket remained above 80% throughout t=43–48 with positive enclosure clearance and four residual wet pockets including the leader. The final winning contacts differed between timesteps. The independent external-source, native-bath and film ledgers remained closed, with total water and salt balance errors below $9\times10^{-14}$ model units. [Extension protocol](extension_protocol.md) · [Audit](summary.json) · [Figure](volume_constrained_slits.png)

These results qualify the tested feasibility projection and late dominance in the fixed-contact preparation. They show that removing permanent water-budget rejection preserves cavity formation under the stronger donor supply, after enough time for the refined run to develop. The time of onset and the winning contact remain timestep-dependent. Fixed cell geometry, the prescribed donor replenishment with unlimited supply, the uncalibrated contact-load proxy and the 5 nm film-entry rule remain assumptions. Moving-geometry development requires its own test with the constrained native slit rule.
