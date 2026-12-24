# Local smoothing prevents short-window recurrence, without qualifying global mechanics

The registered [defect-recovery test](junction_defect_recovery.md) completed all
24 paths in 440.1 seconds. All registered numerical gates pass. The selected
weakness does not return after local smoothing over 0.1 model time, and the
seeded unwanted phase decays. Weaknesses elsewhere remain. This closes the
bounded recurrence question; it does not qualify a production mechanics repair.

## Matched outcomes

The two source fields are the same inherited fine-grid junction experiment at
two parent timesteps, not independent developmental histories. Each has original
and locally smoothed preparations, a sham and two seed amplitudes, and two
continuation timesteps. The full domain, fixed exterior, energy and coefficients
are unchanged. Smoothing explicitly changes the starting state within radius
0.12; the inner radius 0.06 receives the full reconstruction.

| Readout over 0.1 model time | Original preparation | Locally smoothed preparation |
|---|---|---|
| Selected-site weakness | Already present and persists; recurrence is not evaluable | Initially cleared; no crossing or confirmed recurrence at either clock |
| Inner-region maps at all 21 observations | Three negative insertion-slope sites persist | No negative insertion slopes or positive linear growth coefficients |
| Final unwanted-phase amount / initial amount | 2.6640–2.6890 | 0.010204–0.010218 (about 98.98% loss) |
| Maximum seeded peak / initial peak | Grows to the final value | 1.0 across every integration step |
| Full-domain susceptible-site count, initial to final | 9 to 9 | 5 to 7 |

Here a negative insertion slope means that adding an infinitesimal amount of
the absent fourth phase lowers the discrete energy; a positive linear growth
coefficient means that a small insertion can initially grow under the mobility
law. The smoothed core's minimum slope stays at least 8.0699 and its maximum
growth coefficient stays at most -26.1623 across saved observations. This is
stronger spatial evidence than inspecting only the selected voxel, but remains
a finite-window, sampled-map result. There are no new developmental histories.

The smoothing shell initially retains one susceptible site, which clears by the
endpoint. All seven final susceptible sites are outside the smoothing support:
core and shell endpoint counts are zero. The final full-domain maximum growth
coefficient is about 52.97–53.18, compared with 37.00–37.17 in original controls.
These maxima can occur at different sites; this is not a matched-site causal
claim. In particular, local smoothing cannot be described as global repair.
Exact absence in shams is an invariant and is not evidence against susceptibility.

Peak, local and integrated seed gains are proportional for this single-voxel
insertion and do not constitute three independent confirmations. The original
branch reproduces the prior local challenge, not an independent replication.

## Verification

A fresh audit reproduces the registered report exactly apart from its timestamp,
checks all 129 source pins and recomputes all 504 saved-field readouts. All 24
endpoint energy/force/eight-step reference and exact-restart probes pass again.
The 87 focused tests pass. Evidence and a reproduction script are in
`archive/study-reviews/2026-11-08-junction-defect-recovery/`.

- All 12 timestep comparisons pass: maximum field difference 2.530e-6 against
  0.002; maximum normalized seed-gain disagreement 0.126% against 2%.
- All eight amplitude comparisons pass: maximum normalized-gain disagreement
  0.0270% against 5%.
- Sham selected-slope/growth differences are at most 0.00219/0.00450 against
  0.05/0.1. Recurrence classifications agree at both clocks.
- Maximum partition error is 8.644e-13 against 1e-10; no step increases energy.
  The fixed exterior is unchanged and all sham growth maps remain resolved.

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/junction-defect-recovery-20261108`.

## Interpretation and decision

The local instability depends on the detailed starting interface profile:
smoothing changes amplification to decay, and continued mechanics does not
recreate the selected defect within the registered window. This does not prove
that the original instability is merely a grid artifact. It also does not resolve
the parent trajectory's failed timestep comparison, lack of stationarity,
full moving spatial convergence or contact-area reconstruction accuracy.

Close this bounded diagnostic sequence without automatically extending the run
or adding another correction sweep. Production mechanics remains unchanged and
the proposed material is not approved for developmental integration. The next
planning milestone is a compact experimental calibration scorecard: identify
which unresolved mechanics errors materially affect tension ratios, doublet
geometry and contact-mediated exchange, define a stopping criterion, and select
one decision-relevant benchmark. Keep species/stage-specific experimental
validation separate from numerical qualification. Biological identity and shape
claims are unchanged by this two-dimensional material test.
