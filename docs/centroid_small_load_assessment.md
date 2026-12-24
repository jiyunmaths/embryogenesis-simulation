# Small-load resting-state test: assessment (centroid-small-load-v1)

> **Review note, 20 November:** F1, F2 and F4 stopped on mesh quality before
> t=32; their rest and release outcomes at that horizon are unresolved. The
> early-stop forecast scores below do not resolve those outcomes. The suggested
> steady-peeling regime and threshold are post-hoc, finite-window hypotheses,
> not established asymptotic behavior. The original analysis is retained.
> See the [current evidence](results_ledger.md).

Claude session, 18 November 2026.

- **Protocol:** [centroid_small_load_protocol.json](centroid_small_load_protocol.json), registered 16 November.
- **Pins:** rechecked unchanged before launch.
- **Output:** `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/centroid-small-load-v1/`, with one subfolder per load.
- **Runs:** all 10 registered paths were run once. Nothing was changed after outcomes were seen. Sections marked *post hoc* were not registered.

The model is uncalibrated, and all values are in model units.

## Registered outcome

Under the registered rule, no load came to rest by t = 32.

"Excess" means relative to the F = 0 run on the same clock. qv_ex is the excess load velocity, Δq_ex the excess load displacement, and "excess reaction" the bond force minus (8A − F), relative to F = 0.

| F | Stop | qv_ex at t = 32 (or stop) / plateau start | Rested (rule: ≤ 0.05) | Excess reaction at end | Identity (rule: ≤ max(0.05, 0.1F)) | Δq_ex | Area vs F0 at end |
|---:|---|---:|---|---:|---|---:|---:|
| 0 | completes t = 32 | — | — | — | — | — | — |
| 0.5 | completes t = 32 | 0.141 | no | 0.039 | holds | 0.086 | −0.23 |
| 1 | quality guard at t = 22.27 | 0.307 | no | 0.149 | fails (0.1) | 0.163 | −0.41 |
| 2 | quality guard at t = 9.08 | 0.648 | no | 0.587 | fails (0.2) | 0.190 | −0.43 |
| 4 | quality guard at t = 4.37 | 0.869 | no | 1.534 | fails (0.4) | 0.215 | −0.43 |

**Numerical gates:**
- No path released.
- The energy residual is at most 3.4e-8, and the coarse/fine ratio is 4.01 for every load.
- The two clocks agree on every readout to 4 or more significant figures. Stop times differ by at most 1e-3.
- All guard stops come from interface triangle quality reaching 0.5.

The F = 0 control drifts slowly: at t = 32 the bond force is 15.88 against 8A = 15.90.

## What the paths show (post hoc)

**Local relaxation time of qv_ex** over successive windows:

| F | Local τ by window | Reading |
|---:|---|---|
| 0.5 | 12.9, 16.7, 17.7, 18.2, 18.4, 18.6, 18.8, 18.9 | levelling off near 19 |
| 1 | 14.8, 20.3, 22.2, 23.3, 24.2, 24.9 | still lengthening at the stop |
| 2 | 21, 37, 45 | heading toward a constant velocity |
| 4 | 145, then no decay | constant excess velocity from t ≈ 2 |

**F = 0.5 looks like a slow approach to rest that 32 time units did not reach.**
- The decay is close to exponential, with a relaxation time of about 19. My design estimate was 8, so the horizon covered only about 1.7 relaxation times.
- The bond force follows 8A − F within 0.04, so the equilibrium identity already holds.
- Extrapolating the last time constant adds about 0.019 more displacement, giving a final Δq_ex of about 0.105, which is a stiffness of about 4.8 per unit load.

**F = 2 and F = 4 settle into steady peeling.** The excess velocity stops decaying, at about 0.018 and 0.049, while the contact keeps shrinking until the guard stops the path.

A straight line through those two steady velocities gives a peeling threshold of about 0.8, with mobility 0.015. That is only two points. It also conflicts with F = 1, which is still decelerating at t = 22. So the onset of steady peeling lies somewhere between about 1 and 2. This is a bracket, not a measured threshold.

**The contact area is very compliant.** At F = 0.5 the contact is already 0.23 smaller than the control at t = 32 (about 12%), so 8A has fallen by about 1.85 under a load of 0.5. The bond force is far from zero: about 13.6.

Every guard stop happens at about the same area deficit, 0.41–0.43 (about 21%), matching centroid-load-release-v1. The mesh guard is effectively a limit on contact shrinkage.

## Forecast scoring

| Item | p | Outcome |
|---|---:|---|
| F0 completes on both clocks | 0.95 | true |
| No release on any path | 0.95 | true |
| F0.5 rested | 0.70 | false (ratio 0.14) |
| F1 rested | 0.55 | false |
| F2 rested | 0.35 | false |
| F4 rested | 0.15 | false |
| Rested set monotone in load | 0.90 | true, trivially (empty set); the decay ratio is also monotone (0.14, 0.31, 0.65, 0.87) |
| Equilibrium identity holds at each rested load | 0.60 | not applicable (no rested load) |
| F0.5 Δq_ex within a factor 2 of F/8.6 = 0.058 | 0.45 | true (0.086, still rising) |
| F4 stops on the quality guard before t = 32 | 0.40 | true |
| Energy gates pass on all paths | 0.75 | true |
| Clock agreement on all loads | 0.80 | true |

The Brier score over the 11 resolved items is 0.156.

The main miss was the time scale. The relaxation time near F = 0.5 is about 19, not the design estimate of 8, which came from the early F = 12 data where the resistance was not yet saturating.

## Interpretation

Under the centroid load, this bonded doublet has two regimes:

- **Slow, compliant relaxation at F ≲ 0.5–1.** The bond force tracks 8A − F as the contact shrinks.
- **Steady peeling of the contact at F ≳ 2.**

Release by the at-rest rule (bond force 8A − F reaching zero) is out of reach at small loads. It would need the contact to shrink to A ≈ F/8, far past the roughly 21% shrinkage the current interface mesh survives.

So in this model, release under modest load is a peeling process. The quantity that matters is the peeling threshold (somewhere between 1 and 2 here), not 8A ≈ 15.7. That threshold comes from the work of adhesion (0.8 per area) and the shape's resistance, with uncalibrated drag setting the rates.

## Limits

- **No resting state was shown under the registered rule.** The rest claim for F = 0.5 is an extrapolation of an exponential decay, labelled post hoc.
- **The peeling-threshold bracket rests on three loads.** The constant-mobility line through two points conflicts with the F = 1 path.
- **The mesh blocks the release question.** The interface mesh limits contact shrinkage to about 21% in every run, so release by peeling cannot be followed without remeshing the contact patch.
- **Nothing is calibrated.** Friction length 0.2, mobility 0.05, the surface tensions and the cohesive depth 0.1 are all uncalibrated. The body-force load is a modelling choice.

**Follow-ups (not registered):**
1. Run F = 0.5 to about t = 100 (5 relaxation times) to confirm rest.
2. Add contact-patch remeshing.
3. Decide whether shrinking the contact from its edge should cost the cohesive energy. That changes which mechanism releases the bond.
