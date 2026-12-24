# Audit of Codex's saved-trajectory cavity-growth study (16 December 2026)

Audited: `docs/cavity_growth_saved_response_assessment.md` (written 22:48), its scripts
`benchmarks/cavity_growth_saved_{exposure,source,response,handoff}.py`, outputs in
`output/cavity-growth-saved-v1/`, and the parent runs in
`output/benchmarks/cavity-growth-rescue-v1/` and `cavity-growth-dense-replay-v1/`.
Nothing of Codex's was edited. My scripts and their outputs are in
`reviews/2026-12-16-claude-cavity-growth-saved-response-audit/`.

## Verdict

Every number I checked reproduces with independent code. The reading needs three additions:
the one responding history is a knife-edge case, the response has the opposite sign to the
embryo, and the model used has no inner mass.

## What reproduces (independent code, saved runs only)

| Claim | Mine | Status |
|---|---|---|
| Cavity at t = 20: about 146 pL slow, 293 pL full, all five | 146.26–146.28, 292.52–292.56 | exact |
| Unresolved share of treated cell-time: 7.40, 5.31, 28.59, 0.70, 8.33% | same | exact |
| Mean absolute signal change in unresolved intervals: 0.0745, 0.0820, 0.2756, 0.0428, 0.0680 | same | exact |
| Endpoint differences 0, 0, 10, 0, 0 | same; all ten NANOG-high to GATA6-high | exact |
| Five sister pairs; four ancestors unresolved at start; six lineages never inside; all ten outside in control | same | exact |
| Early signal +0.10 for those ancestors near t = 9.75; tissue mean below control by 10.9375 | +0.099 to +0.101; -0.0009 | exact |
| At t = 20 in 1313: signal -0.409, source -12.5%; others +0.151 to +0.155, source -1.4 to -1.6% | -0.409, -12.47%; +0.152 to +0.155, -1.43 to -1.50% | exact |
| Pulse table 1311: 0/0, 0/0, 64/28 | same (own replay loop, LSODA) | exact |
| Pulse table 1313: 28/2, 44/12, 76/76 | same (own loop, linear interpolation of the dense tape) | exact |
| Early-difference replay: 16 switches including all 10 native | same 16 addresses | exact |
| Later difference: 0 conversions, 16 toward NANOG; full: 6 of 10 and 10 toward NANOG | same | exact |
| State handoff at 10.75: same 16 in 1313, 0 in 1311 | same 16 addresses; 0 | exact |
| Sham replays recover all 128 labels | 0 differences in both histories | exact |

Not rerun by me, checked against the output files only: the 1311 slow-arm pulse replay
(0/0, 0/0, 64/62), the two-solver agreement figures, and the late-response ancestry counts.

## What the assessment does not say

1. **History 1313 sits on a tipping point (post hoc, my extra pulses).** A pulse of +0.01
   signal units for 1.5 time units at t = 9.125 switches 12 end labels to GATA6-high,
   including all ten native targets. A pulse of -0.01 switches 12 the other way. The signal
   itself is about 4.0 units, so this is a 0.25% change. In 1311, pulses of -0.1 to +0.5
   change nothing; +1 switches 60. Slower growth changes the early signal by about +0.10.
   That is ten times the margin in 1313 and at least five times below the margin in 1311.
   The study therefore measures how close one history is to its tipping point, not a
   mechanism by which cavity growth sets identity.
2. **Other perturbations give the same switches in 1313.** The parent study's hold-and-replay
   sham (no growth change) switched 16 end labels, the same 16 addresses as the
   early-difference replay and the handoff. The coarse-step control (0.125) differs from the
   fine control in 22 end labels (78:50 against 76:52). The 1313 control is also the only one
   that does not end 64:64, and the only one with unresolved cells left at t = 20 (8).
3. **The sign is opposite to the embryo.** Slower growth raises the early signal and turns
   NANOG-high cells GATA6-high. In Ryan 2019, less expansion lowers the primitive-endoderm
   marker. This is the same wrong sign as `lumen-sign-v1`.
4. **There is no inner mass in these runs.** Strictly inside cells at the end: 0, 1, 0, 0, 0 in
   the controls and 6, 3, 3, 8, 6 in the slow arms. The assessment says the inside set is too
   small; it is in fact empty in four of five controls. (Slow growth keeping more inside cells
   agrees with `inner-loss-tracks-volume`.)
5. **The parent protocol's own rule is not met for 1313.** It asks for qualification at both
   steps; the coarse slow run for 1313 failed on GPU memory. The assessment notes this.

## Process notes

- The registration files are written by the scripts at run time; there are no forecasts or
  pass criteria. The split time 10.75 and the solver amendment were chosen after seeing data,
  and both are declared. The two failed preflights are kept.
- No tests cover the four scripts.
- The choice of 1311 as the non-responder is stated to precede the replay; I cannot verify it.

## What follows

- A cavity-to-identity test should use a model in which fates are still open while the cavity
  grows and in which an inner mass exists: the confirmed configuration, inner-mass scoring.
- Report the margin of each history (smallest pulse that changes an end label) next to any
  response, so a tipping-point history is not read as a mechanism.
- The embryo targets are three separate ones (deflation, pump inhibitor, signal placed in the
  cavity); the model currently has no route for the third.
