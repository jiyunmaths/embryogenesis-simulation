# Post-cue equilibrium and stability: completed assessment

**Recovery passes near an unstable intermediate equilibrium, while the saved
post-cue endpoints are still far from equilibrium.** The previous final-window
profile counts therefore describe active reorganization. They do not measure
settled cell assignments or asymptotic memory.

The [registered protocol](cue_equilibria.md), [configuration](cue_equilibria_config.json)
and [launch record](cue_equilibria_launch.json) precede this analysis.
The separate saved-output audit recomputes full-equation residuals, spectra
and local predictions. A further [read-only reconstruction](../archive/study-reviews/2026-11-05-cue-equilibria/review.json)
with [code](../archive/study-reviews/2026-11-05-cue-equilibria/review.py) verifies
95 hashes and sixteen canonical states. Original cue outputs are unchanged.
New diagnostic outputs are on data4 under
`output/studies/whole-generation-cue-equilibria-h1203`.

## What was tested

Use the accepted native/high/low cue-study trajectories from the same four
32/64-cell snapshots, both source clocks and all five numerical input variants:
one reused developmental history, 1203. The earlier exact native/sham
comparison is retained. Geometry, transport, secretion/uptake, clearance and
intracellular kinetics are unchanged. There is **no new scientific time
integration**, cue dose, recovery horizon or developmental history.

The exact stationary reduction solves F=H^-1 diag(q) N and G=F/(1+N^2),
where H=diag(theta E+u)+ell^2 L. The physical response is not row-normalized.
Sixty searches start from actual endpoint N; four more start from the declared
intermediate guess. All roots are checked against the full N/G/F equations
and refined independently in full concentration coordinates. Stability uses
the full 3n tissue Jacobian, excluding budget and reservoir neutral directions.

## The intermediate state is an unstable equilibrium

Both source clocks find a slightly nonuniform intermediate root in which every
cell is intermediate at all three thresholds. The two clocks agree within
1.70e-7 maximum log concentration in 32 cells and 8.97e-8 in 64 cells.

| Tissue | Growing modes in full tissue Jacobian | Largest real eigenvalue, refined clock |
| --- | ---: | ---: |
| Undivided 32 cells | 31 | +0.992704 per model time unit |
| Post-division 64 cells | 63 | +1.005641 per model time unit |

These positive eigenvalues mean that small perturbations in the corresponding
directions grow near this equilibrium. They do not specify which individual
cells eventually become N-high. Many unstable directions exist; a single
selected eigenvector would not explain the whole trajectory. This is a
local instability of the coupled regulatory network, not a demonstration of
a new mechanical axis or a continuum wavelength-selection mechanism.

## Saved trajectories follow the local tangent dynamics

All **40 registered local checks**—two tissues, two cues, both clocks and five
input variants—pass their eligibility and prediction gates. Their closest
saved states are within 0.01133–0.01744 maximum log concentration of the
intermediate root. High-cue passages occur at elapsed 15.55/15.60 and low-cue
passages at 16.30/16.35, after withdrawal at 12. These are closest sampled
passage times, not differentiation onset times.

For the next one-unit window, the full linearized dynamics predicts the
observed perturbation with **1.00–1.52% normalized error**, below the registered
10% limit. Every window remains within log distance 0.1 of the root.

![Observed and full-linearized local recovery](../archive/study-reviews/2026-11-05-cue-equilibria/local-passage.png)

The distance initially falls and then rises within the shown windows. The
registered stricter test of **net growth from the start to the end of the
whole window** passes only for the 32-cell high-cue arm: 10/40 numerical
checks, representing that one nested arm, not ten independent tissues. The
other arms have good local predictions but no net growth over the chosen
window; decaying components still contribute to the total norm. Do not move
the window after seeing this result or call all forty checks net departures.

Together, the verified instability and accurate local trajectory predictions
support passage near an unstable intermediate state during recovery. This is
more specific than inferring memory from a late categorical readout. It does
not identify a global basin or prove which pattern is eventually selected.

## Endpoint stationarity and candidate equilibria

No sampled endpoint passes the strict registered relative/absolute RHS
stationarity gates of 1e-8. The magnitudes differ substantially:

| Source condition | Maximum relative RHS over input variants/clocks | Distance to endpoint-seeded root, maximum log concentration |
| --- | ---: | ---: |
| Native 32-cell control | 6.62–6.84e-8 | 1.13–1.18e-7 |
| Native 64-cell control | 3.76–3.88e-8 | 6.16–6.36e-8 |
| High cue, 32 cells | 0.9336 | 3.667–3.668 |
| Low cue, 32 cells | 0.9263 | 3.951–3.952 |
| High cue, 64 cells | 1.1424 | 4.347–4.402 |
| Low cue, 64 cells | 1.1612 | 4.736–4.737 |

The native controls are extremely close to their locally stable equilibria,
but they still fail the declared 1e-8 stationarity test; that threshold is not
relaxed. Post-cue endpoints have order-one relative rates and are far from
the roots obtained by the declared searches. Those distances are to the
specific candidates found, not to every possible attractor.

All 64 searches produce residual-qualified roots. Their stability and the
reproducibility of selecting a particular root are separate questions:

| Endpoint seed | Candidate at refined clock | Root-selection comparison across variants and clocks |
| --- | --- | --- |
| Native 32 cells | Stable, 16 N-high / 16 G-high | Qualified |
| High cue, 32 cells | Unstable; one intermediate cell | Qualified |
| Low cue, 32 cells | Stable, 16 N-high / 16 G-high | Qualified |
| Native 64 cells | Stable, 32 N-high / 32 G-high | Qualified |
| High cue, 64 cells | Unstable; seven intermediate cells | **Unresolved** |
| Low cue, 64 cells | Unstable; five intermediate cells | Qualified |

The high-cue 64-cell search converges to different saddles at the two source
clocks: maximum root log difference **1.3552**, above 0.01, with different
cell labels and six versus seven unstable directions. Every individual root
passes its residual and independent-equation checks. This is retained as a
failure to reproduce root selection, not repaired with alternate seeds, and
not transferred to the earlier accepted finite-window cue trajectories.
Five of six paired root-selection comparisons qualify.

A separately labeled **post hoc assignment comparison** finds that the stable
32-cell low-cue candidate has the opposite categorical assignment to the
native stable root at all 32 sites, at both clocks. Thus at least two stable
pattern assignments exist on that frozen network. The recovery endpoint is
still far from this candidate: root convergence does not show that the
observed trajectory reaches it. The 64-cell searches do not establish the
absence of other stable patterns.

## Numerical acceptance and scope

All four source contexts finish, with 64/64 residual-qualified root candidates
and four accepted intermediate references. Maximum accepted-root relative RHS
is 2.01e-12; maximum independent spectral-abscissa discrepancy is 1.60e-13.
Reconstructing the local predictions by direct matrix exponentials agrees
with the primary repeated-propagator calculation within 3.32e-13 in prediction
error. All full spectra, positivity, provenance and input hashes pass the audit.
The single unresolved root-selection comparison remains visible.

Five focused tests include analytic reduced derivatives, non-normalized
clearance response, independent full-state spectra, explicit failed search
records, a synthetic tangent prediction and an actual spawned 64-search
workflow. Four single-thread CPU workers finish the scientific analysis and
audit in **6.9 seconds**, at **10:41:17 EST on 5 November 2026**. All new arrays
are small; the 120-cubed mechanical solver is not used.

Close this bounded diagnostic. The strongest supported interpretation is
**reversible instruction followed by reorganization through an unstable
intermediate state**, with eventual attractor selection still unresolved.
Keep late-window categories as finite-window observations. Return scientific
priority to independent development with ongoing division and matched
mechanical/polarity controls, rather than extending this frozen memory grid.
All evidence here remains nested in history 1203. The old moving individual-
trajectory exclusion stays failed; no new shape, autonomous identity or
multigeneration inheritance claim is added, and no further run is queued.
