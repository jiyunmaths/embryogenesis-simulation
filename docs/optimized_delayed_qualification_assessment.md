# Optimized moving wait/challenge: scoped qualification assessment

The optimized backend reproduces the accepted original-backend results through the selected full moving wait and delayed challenge, with all registered numerical gates and scientific classifications preserved. This extends its numerical qualification to the explicitly tested mature preparations; it does not qualify every developmental or mechanical configuration.

## Scope and result

Histories 1101 and 1103; low recipient context; low/high target chemical states; both dt=0.001875/0.0009375; control and both signed chemical pulses. Eight optimized waits run t330–354, followed by 24 challenges/controls to t378. Each challenge starts from its own optimized waiting endpoint, preserving accumulated backend differences. Original reviewed trajectories are the references. This is 32 numerical validation paths in two existing histories, not new independent biological replication.

All eight history/sign/window state-effect classifications match the original results at both clocks. Primary state-effect RMS separations remain approximately 0.530 in history 1101 and 0.504 in history 1103, above the 0.01 minimum resolution threshold. These are retained coupled-tissue responses, not evidence of autonomous target identity.

| Optimized versus original metric | Maximum discrepancy | Registered limit |
| --- | ---: | ---: |
| Chemical log concentration | 1.959e-9 | 1e-5 |
| Polarity | 2.490e-11 | 1e-5 |
| Relative volume | 1.245e-9 | 1e-5 |
| Relative transport | 4.380e-8 | 1e-5 |
| Endpoint visible phase | 5.960e-8 | 2e-5 |
| Endpoint effective phase | 5.368e-9 | 2e-5 |
| Dose-normalized response waveform | 6.982e-6 | 1e-5 |

The normalized waveform check is the tightest: a small delivered dose amplifies tiny trajectory differences. Its pass should not be generalized to smaller doses, new parameters or longer horizons without checking those cases. No unmatched observations occurred.

All 32 paths, 16 timestep pairs and eight history/sign/window state-effect records pass the independent saved-data audit. Maximum BDF frozen-reference log discrepancy is 1.108e-10; maximum normalized BDF waveform discrepancy is 8.167e-08, below 1e-5. The audit took 10.3 minutes. No thresholds were changed.

The audit verifies source/input/output hashes, optimized checkpoint tags/provenance, exact conversion of prepared chemistry, challenge ancestry and dose accounting, original-versus-optimized trajectory and endpoint differences, all 16 timestep pairs, and reconstructed response waveforms/classifications. Independent BDF integrations check all 32 frozen references, including normalized pulse-minus-control responses. Recorded CPU-prefix and exact restart/replay results are verified as records; full mechanics were not rerun by a separate implementation during the saved-data audit.

## Performance: step gain did not become a total-run gain

Coordinator wall time was 39,462.8 seconds (10 h 58 min). Summed optimized path times were 38,952.2 seconds; the corresponding historical original paths totalled 38,143.3 seconds. That is about 2.1% longer, not a demonstrated total-runtime speedup. The runs occurred at different times and conditions, so this historical comparison is not a controlled speed benchmark.

The controlled short benchmark still establishes approximately 1.33× simulation-step speed (25% less step time). Optimized checkpoint writes in that benchmark took roughly 115–117 seconds. Checkpoint conversion/compression and reference checks are substantial overhead and plausibly offset the step savings; this run does not isolate their exact contribution. Do not advertise 25% faster complete scientific studies from the kernel timing alone.

## Adoption and next step

Use the explicitly versioned optimized backend for new supported mature protocols within the tested scope, as the user requested; retain original checkpoints and solver as references. Validate changed contexts or assay rules separately. High recipient context, history 1102, other parameters/doses, division and nonconstant adhesion remain outside this full-window qualification. No default dashboard or historical runner is silently changed.

The scientific next question remains whether the target retains its response under a matched **current** neighbor environment; a small frozen-geometry assay can address that before another long GPU run. For practical acceleration, the next engineering priority is a controlled checkpoint/I/O benchmark and provenance-preserving reduction of repeated compression, with exact restore tests. Faster kernels alone have not reduced total time in this comparison. Neither follow-up was launched by this assessment.

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/optimized-delayed-qualification`. See [design](optimized_delayed_qualification.md), [acceptance](optimized_delayed_qualification_assessment.json), [audit](../archive/study-reviews/2026-10-19-optimized-delayed-qualification/review.json) and [short speed benchmark](optimized_rebenchmark_assessment.md).
