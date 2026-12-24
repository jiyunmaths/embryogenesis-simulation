# Centroid-load release test: assessment (centroid-load-release-v1)

> **Dimensional correction, 20 November:** The statement below that edge
> peeling is “ten times cheaper per area” directly compares unlike quantities.
> For the assumed cohesive energy, `8A` is the initial derivative with respect
> to gap, hence a force; `0.8` is an energy per area. The cohesive term tends
> to `0.8A` as the gap becomes large. A comparison of peeling and opening
> requires the work along specified paths, including their changing areas and
> geometry. The original interpretation is retained below for provenance, but
> the numerical factor ten is not a valid energy comparison.

Claude session, 16 November 2026.

- **Protocol:** [centroid_load_release_protocol.json](centroid_load_release_protocol.json), registered before any loaded path was run.
- **Pins:** `registration_pins.json` in the output directory.
- **Output:** `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/centroid-load-release-v1/`, with one `F*_dt*.json` and `.npz` per path, plus run logs.
- **Runs:** all 8 registered paths were run once. Nothing was changed after outcomes were seen.

The model is uncalibrated. Rates and thresholds are in model units and are not a biological detachment prediction.

## Results

| Path | Stop | Released | Notes |
|---|---|---|---|
| F0, dt 1/1024 and 1/2048 | completes t = 4 | no | Reaction 15.68 against 8A = 15.72 at t = 4. The start still spreads slowly (speed 1.8e-3, area +0.006). |
| F12, both clocks | quality guard at t = 1.558 | no | Speed stays near 0.07–0.08. Contact area falls from 1.96 to 1.54. Reaction falls from 9.60 to 5.90, while 8A − F falls from 3.67 to 0.33. |
| F24, both clocks | quality guard at t = 0.837 | no | Reaction falls from 3.59 to 0.49, with 168/336 near-release intervals, all refined positive. Speed is 0.153 at the stop against 0.161 at the plateau start. |
| F40, both clocks | released, then quality guard at t = 0.545 | yes | Bracketed release at t = 0.0060879 (F = 31.170), clocks agree to 1.2e-10. Gap is 0.18 at the stop, with gap velocity 0.53. |

**Numerical gates:**
- Volume error ≤ 2.4e-15 and KKT ≤ 1.9e-13 on every path.
- The energy residual is at most 2.9e-6, which passes 1e-4·max(1, D) on every path.
- The coarse/fine residual ratio is 4.01 on all four loads, which is second order.
- Release time agrees across clocks. F12 end reactions agree within 0.0011 at the slightly different stop times.
- Every guard stop came from interface triangle quality reaching 0.5. Embedding and separation audits did not fire.

## What happened

**The static threshold works.** F40 released at F = 31.17, within 0.1% of the static instantaneous zero-reaction load (31.2), on both clocks.

**There is no bonded resting state at F = 12 or F = 24.** The load still does work steadily, but the motion is now real shape change, not the tangential vertex sliding of the nodal load. The q velocity is steady (about 0.165 at F12, about 0.34 at F24) and the contact area shrinks.

Energy accounting over each plateau, using q increments from W/F (post hoc):

| Load | Δq | Stored energy rise per unit q | Share of load work dissipated |
|---:|---:|---:|---:|
| 12 | 0.260 | 0.85 | 93% |
| 24 | 0.295 | 1.16 | 95% |

The stored energy rises only about 1 per unit q, far below F. The load is opposed almost entirely by drag, not by a growing elastic or surface-energy resistance. Along these paths nothing approaches a static balance.

**The contact peels.** The bonded reaction is 8A − F plus a drag term. That drag term stays large: about 5.6 at F12 and about 12 at F24 at the stop. The area A itself shrinks, at about −0.32 per unit time late in F12. The reason is in the model's energy:

- The cohesive term 0.8A(1 − e^(−g/0.1)) charges 8 per unit area to open the gap normally.
- Shrinking the bonded contact by moving its edge costs only the surface-energy difference: 2γ_medium − γ_contact = 0.8 per unit area.

So peeling the contact edge is ten times cheaper per area than opening the gap. Under a pull, the doublet zips its contact inward instead of resting.

**"Release at rest near 8A" therefore has no fixed target.** 8A falls as the contact peels:
- F12 would reach 8A = 12 at about t = 1.69. The drag excess would still keep the reaction positive at that point.
- At F24 the reaction was falling roughly linearly toward zero. The trend crosses zero at about t = 0.99, just after the guard stop at 0.837.
- Any release at F24 would come from peeling, not from relaxation: the shape speed was still 95% of its plateau-start value.

**F40 open phase:**
- After release the shared shape keeps elongating, and the interface degrades until the guard stops the path at t = 0.545.
- In the shared-shape open phase, the two cells still share one interface geometry. The load gradient on x therefore still deforms the shape, where two independent cells under uniform body forces would mostly translate.
- This is a limitation of the shared-shape open phase, not a release result.

## Forecast scoring

| Item | p | Outcome |
|---|---:|---|
| F0: no release and completes | 0.95 | true |
| F40: released in ramp, within 10% of 31.2 | 0.80 | true (31.17) |
| F12: completes to T without guard stop | 0.55 | false (t = 1.56) |
| F12: no release through T | 0.90 | unresolved (no release before the guard stop; T not reached) |
| F12: end reaction within 1.0 of 8A_end − 12 | 0.45 | false (5.90 vs 0.33) |
| F24: released within T on both clocks | 0.55 | false (guard stop at 0.837 with reaction 0.49) |
| If F24 released: speed ≤ ½ plateau-start speed | 0.60 | not applicable |
| Release-time clock agreement (released arms) | 0.80 | true |
| F40 completes including open phase | 0.40 | false (t = 0.545) |
| Energy gates pass on all paths | 0.70 | true |

The Brier score over the 8 resolved items is 0.143.

The miss was structural. I forecast that the centroid load would allow a resting state with F below the instantaneous threshold. It does not, because the contact area is not protected by the cohesive law.

## What this does and does not establish

**Established:**
- The geometric load fixes the sliding artifact. Work now goes into real elongation and peeling of the contact.
- The instantaneous release threshold predicted statically (31.2) is reproduced dynamically.
- The integrator is second order and well conserved on all paths.

**Not established:**
- That the bonded doublet rests under any nonzero load. If it does, it would be at loads comparable to the stored-energy slope, of order 1, not near 8A.
- Release by relaxation. No path showed the shape slowing before release.
- Anything past an interface-quality limit of 0.5. The interface patch keeps its connectivity while it shrinks by about 21%, so peeling cannot be followed further without remeshing the contact patch.

**What a follow-up would need (not registered):**
1. Small plateaus (for example F = 0.5, 1, 2, 4) to find whether a bonded resting state exists at all, and at what load.
2. Contact-patch remeshing or an adaptive interface, so peeling can be followed until 8A − F + drag reaches zero.
3. A decision on the model: should peeling the contact edge cost the cohesive energy, as a bond law with an edge (contact-line) energy would? That would change which mechanism releases the bond.
